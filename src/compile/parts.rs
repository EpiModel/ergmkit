//! A toggle's linear predictor from precomputed parts.
//!
//! The change statistics of a dyad-independent term at dyad (i, j) depend only
//! on the attributes of i and j, so the linear predictor of a toggle splits:
//!
//! `eta(i, j) = c + a_i + a_j + T[t_i, t_j] + r(i, j; y)`
//!
//! - `c`, the constant terms (`edges`);
//! - `a`, one value per node: the nodal terms (`nodefactor`, `nodecov`);
//! - `T`, one value per pair of node types: the categorical dyadic terms
//!   (`nodematch`, `nodemix`), a node's type being its codes of the attributes
//!   these terms read, in mixed radix;
//! - `r`, the other terms, evaluated at each toggle from their change
//!   statistics: the degree terms, `absdiff`.
//!
//! eta, i, j and y are the notation of `DESIGN.md`'s table; the other letters
//! are this decomposition's own.
//!
//! An [`EtaDecomposition`] says which part each term goes to. It depends on the
//! model and on which coefficients are -Inf, not on the population.
//! [`EtaParts`] hold the decomposition's values for a population and
//! coefficients; building them costs `O(n_nodes)` and a table of `types^2`
//! cells.
//!
//! A [`CompiledStergm`](crate::CompiledStergm) builds the parts once and
//! updates them in place as coefficients, attributes and the population
//! change. The chains are those of the per-term linear predictor
//! (`EtaDecomposition::residual`: every term evaluated at every toggle). The
//! two sum in different orders, so they could in principle differ in the last
//! bit; no test or benchmark chain ever has.

use crate::compile::model::distinct;
use crate::compile::pair::NodePair;
use crate::compile::term::{AnyTerm, NetworkView, Split, Term};
use crate::math::eta_from;
use crate::{Attributes, CategoricalId, Coefs, Dyad, Error, Model, StergmCoefs, StergmModel};
use std::ops::Range;

/// The most node types of a table: beyond, the table terms go to the remainder
/// (a table has `MAX_TYPES^2` cells).
pub(crate) const MAX_TYPES: usize = 1024;

/// Where a term's contribution to the linear predictor comes from.
///
/// It follows from the term's [`Split`], which is the term's alone: a
/// [`Split::Dyadic`] term goes to the [`Table`](Part::Table) if categorical,
/// to the [`Residual`](Part::Residual) if not (`absdiff`), or if it names no
/// attribute to make node types from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Part {
    /// The same for every dyad (`c`).
    Constant,
    /// A value per node, summed over the dyad's two nodes (`a`).
    Nodal,
    /// A value per pair of node types (`T`).
    Table,
    /// Evaluated at each toggle (`r`).
    Residual,
}

/// An attribute of the type coding: its name and number of levels.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct TableAttribute {
    /// The attribute's name.
    pub name: String,
    /// Its number of levels.
    pub levels: u32,
}

/// Which part each term of a model goes to, and the node types of its table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct EtaDecomposition {
    /// One per term, in the model's order.
    pub parts: Vec<Part>,
    /// The attributes of the table terms. A node's type is
    /// `sum_k code_k * prod_{l < k} levels_l`: the first attribute varies
    /// fastest. Empty without a table.
    pub table: Vec<TableAttribute>,
}

impl EtaDecomposition {
    /// The decomposition of `model` on `attributes` (their levels and names),
    /// with `coefs` (which ones are -Inf).
    pub fn new(model: &Model, attributes: &Attributes, coefs: &Coefs) -> Self {
        let values = coefs.values();
        let mut parts: Vec<Part> = model
            .terms_with_ranges()
            .map(|(term, range)| match term.split() {
                Some(Split::Constant) => Part::Constant,
                // a numeric nodal term at -Inf would give -Inf * 0 at a node of value 0
                Some(Split::Nodal)
                    if term.is_categorical() || values[range].iter().all(|v| v.is_finite()) =>
                {
                    Part::Nodal
                }
                // without attributes there are no node types: the general case
                Some(Split::Dyadic)
                    if term.is_categorical() && !term.attribute_ids().is_empty() =>
                {
                    Part::Table
                }
                _ => Part::Residual,
            })
            .collect();
        let mut ids = distinct(
            model
                .terms()
                .zip(&parts)
                .filter(|(_, p)| **p == Part::Table)
                .flat_map(|(term, _)| term.attribute_ids()),
        );
        let n_types = ids
            .iter()
            .try_fold(1usize, |n, &id| {
                n.checked_mul(attributes.levels(id) as usize)
            })
            .unwrap_or(usize::MAX);
        if n_types > MAX_TYPES {
            for p in &mut parts {
                if *p == Part::Table {
                    *p = Part::Residual;
                }
            }
            ids.clear();
        }
        let table = ids
            .iter()
            .map(|&id| TableAttribute {
                name: attributes.name(id).to_owned(),
                levels: attributes.levels(id),
            })
            .collect();
        Self { parts, table }
    }

    /// Every term evaluated at each toggle: the per-term linear predictor.
    #[cfg(test)]
    pub fn residual(model: &Model) -> Self {
        Self {
            parts: vec![Part::Residual; model.n_terms()],
            table: Vec::new(),
        }
    }

    /// Whether some terms go to the table `T`.
    pub fn has_table(&self) -> bool {
        !self.table.is_empty()
    }

    /// The number of node types, 0 without a table.
    pub fn n_types(&self) -> usize {
        if self.table.is_empty() {
            0
        } else {
            self.table.iter().map(|a| a.levels as usize).product()
        }
    }

    /// The codes of the table's attributes of node type `ty`: the inverse of a
    /// node's type (`EtaParts::type_of`), the first attribute varying fastest.
    pub fn codes_of_type(&self, ty: usize) -> Vec<u32> {
        let mut rest = ty as u32;
        self.table
            .iter()
            .map(|a| {
                let code = rest % a.levels;
                rest /= a.levels;
                code
            })
            .collect()
    }
}

/// A model's [`EtaDecomposition`] with its values for a population and
/// coefficients.
#[derive(Clone, Debug)]
pub(crate) struct EtaParts {
    decomposition: EtaDecomposition,
    // the decomposition's table attributes in the population's table
    ids: Vec<CategoricalId>,
    // the decomposition's number of node types
    n_types: usize,
    // the remainder's terms: their positions in the model, in its order
    residual: Vec<usize>,
    coefs: Coefs,
    constant: f64,
    nodal: Vec<f64>,
    types: Vec<u16>,
    table: Vec<f64>,
}

impl EtaParts {
    /// The parts of `model` (built on `attributes`) with `coefs`.
    pub fn new(model: &Model, attributes: &Attributes, coefs: &Coefs) -> Self {
        Self::with_decomposition(
            EtaDecomposition::new(model, attributes, coefs),
            model,
            attributes,
            coefs,
        )
    }

    /// The parts of `decomposition`: [`new`](Self::new) with another
    /// decomposition, such as `EtaDecomposition::residual`.
    ///
    /// # Panics
    ///
    /// If `decomposition` does not have one part per term of `model`, has more
    /// than [`MAX_TYPES`] node types, or names an attribute `attributes` lacks.
    pub fn with_decomposition(
        decomposition: EtaDecomposition,
        model: &Model,
        attributes: &Attributes,
        coefs: &Coefs,
    ) -> Self {
        assert_eq!(
            decomposition.parts.len(),
            model.n_terms(),
            "the decomposition has one part per term"
        );
        let n_types = decomposition.n_types();
        // a node's type is kept as a u16
        assert!(
            n_types <= MAX_TYPES,
            "the decomposition has {MAX_TYPES} node types at most"
        );
        let ids = table_ids(&decomposition, attributes).expect("the table's attributes");
        let residual = decomposition
            .parts
            .iter()
            .enumerate()
            .filter(|(_, p)| **p == Part::Residual)
            .map(|(k, _)| k)
            .collect();
        let mut parts = Self {
            decomposition,
            ids,
            n_types,
            residual,
            coefs: coefs.clone(),
            constant: 0.0,
            nodal: Vec::new(),
            types: Vec::new(),
            table: Vec::new(),
        };
        parts.constant = parts.compute_constant(model, attributes);
        parts.table = parts.compute_table(model, attributes);
        parts.nodal = parts.all_nodal(model, attributes);
        parts.types = parts.all_types(attributes);
        parts
    }

    /// The decomposition.
    pub fn decomposition(&self) -> &EtaDecomposition {
        &self.decomposition
    }

    /// `c`.
    pub fn constant(&self) -> f64 {
        self.constant
    }

    /// `a`, one value per node.
    pub fn nodal(&self) -> &[f64] {
        &self.nodal
    }

    /// `T`, by row: `table[k * n_types + l]` for a lower node of type k.
    pub fn table(&self) -> &[f64] {
        &self.table
    }

    /// Each node's type, if the decomposition has a table.
    #[cfg(test)]
    pub(crate) fn types(&self) -> &[u16] {
        &self.types
    }

    /// The terms of `model` that go to `part`, with the positions of their
    /// statistics.
    pub(crate) fn terms_of<'m>(
        &'m self,
        model: &'m Model,
        part: Part,
    ) -> impl Iterator<Item = (&'m AnyTerm, Range<usize>)> {
        model
            .terms_with_ranges()
            .zip(&self.decomposition.parts)
            .filter(move |(_, p)| **p == part)
            .map(|(tr, _)| tr)
    }

    /// The linear predictor of the terms of `part` at the dyad of `pair`,
    /// summed term by term; `changes` has the model's length.
    fn pair_eta(&self, model: &Model, part: Part, pair: &NodePair, changes: &mut [f64]) -> f64 {
        let mut eta = 0.0;
        for (term, range) in self.terms_of(model, part) {
            let out = &mut changes[range.clone()];
            out.fill(0.0);
            pair.add_change(term, out);
            eta += eta_from(0.0, out, &self.coefs.values()[range]);
        }
        eta
    }

    /// `c`: the constant terms' linear predictor, the same at every dyad.
    fn compute_constant(&self, model: &Model, attributes: &Attributes) -> f64 {
        let mut changes = vec![0.0; model.len()];
        self.pair_eta(
            model,
            Part::Constant,
            &NodePair::new(attributes),
            &mut changes,
        )
    }

    /// `T`: for each pair of types, the table terms' linear predictor at a
    /// dyad between two nodes of these types.
    fn compute_table(&self, model: &Model, attributes: &Attributes) -> Vec<f64> {
        let t = self.n_types;
        let codes: Vec<Vec<u32>> = (0..t)
            .map(|k| self.decomposition.codes_of_type(k))
            .collect();
        let mut pair = NodePair::new(attributes);
        let mut table = vec![0.0; t * t];
        let mut changes = vec![0.0; model.len()];
        for k in 0..t {
            pair.set_codes(0, &self.ids, &codes[k]);
            for l in 0..t {
                pair.set_codes(1, &self.ids, &codes[l]);
                table[k * t + l] = self.pair_eta(model, Part::Table, &pair, &mut changes);
            }
        }
        table
    }

    /// The nodal value of `node`.
    fn nodal_of(&self, model: &Model, attributes: &Attributes, node: u32) -> f64 {
        let mut a = 0.0;
        for (term, range) in self.terms_of(model, Part::Nodal) {
            a += term.node_eta(attributes, &self.coefs.values()[range], node);
        }
        a
    }

    /// The nodal values of every node, term by term (the sums of `nodal_of`, in
    /// the same order).
    fn all_nodal(&self, model: &Model, attributes: &Attributes) -> Vec<f64> {
        let mut nodal = vec![0.0; attributes.n_nodes()];
        for (term, range) in self.terms_of(model, Part::Nodal) {
            term.add_node_etas(attributes, &self.coefs.values()[range], &mut nodal);
        }
        nodal
    }

    /// The type of `node`: its codes of the table's attributes, in mixed radix
    /// (the inverse of [`EtaDecomposition::codes_of_type`]).
    pub(crate) fn type_of(&self, attributes: &Attributes, node: u32) -> u16 {
        let mut t = 0u32;
        for (&id, a) in self.ids.iter().zip(&self.decomposition.table).rev() {
            t = t * a.levels + attributes.code(id, node);
        }
        t as u16
    }

    /// The types of every node, attribute by attribute (`type_of`).
    fn all_types(&self, attributes: &Attributes) -> Vec<u16> {
        if self.ids.is_empty() {
            return Vec::new();
        }
        let mut types = vec![0u32; attributes.n_nodes()];
        for (&id, a) in self.ids.iter().zip(&self.decomposition.table).rev() {
            for (t, &c) in types.iter_mut().zip(attributes.codes(id)) {
                *t = *t * a.levels + c;
            }
        }
        types.into_iter().map(|t| t as u16).collect()
    }

    /// Whether a nodal or table term reads the categorical column `id`.
    pub(crate) fn reads(&self, model: &Model, id: CategoricalId) -> bool {
        self.ids.contains(&id)
            || self
                .terms_of(model, Part::Nodal)
                .any(|(t, _)| t.attribute_ids().contains(&id))
    }

    /// The coefficients.
    pub(crate) fn coefs(&self) -> &Coefs {
        &self.coefs
    }

    /// New coefficients (of the same model): the parts whose coefficients
    /// changed are recomputed.
    pub(crate) fn set_coefs(&mut self, model: &Model, attributes: &Attributes, coefs: &Coefs) {
        let (old, new) = (self.coefs.values(), coefs.values());
        let changed = |part| {
            self.terms_of(model, part)
                .any(|(_, range)| old[range.clone()] != new[range])
        };
        let (constant, table, nodal) = (
            changed(Part::Constant),
            changed(Part::Table),
            changed(Part::Nodal),
        );
        self.coefs = coefs.clone();
        if constant {
            self.constant = self.compute_constant(model, attributes);
        }
        if table {
            self.table = self.compute_table(model, attributes);
        }
        if nodal {
            self.nodal = self.all_nodal(model, attributes);
        }
    }

    /// The nodal values of every node, after a numeric attribute changed: the
    /// node types read categorical attributes only, so they stay.
    pub(crate) fn refresh_nodal(&mut self, model: &Model, attributes: &Attributes) {
        self.nodal = self.all_nodal(model, attributes);
    }

    /// The nodal values and types of every node, after the population was
    /// replaced.
    pub(crate) fn refresh_all_nodes(&mut self, model: &Model, attributes: &Attributes) {
        self.nodal = self.all_nodal(model, attributes);
        self.types = self.all_types(attributes);
    }

    /// The nodal values and types of `nodes`, after their attributes changed.
    pub(crate) fn refresh(&mut self, model: &Model, attributes: &Attributes, nodes: &[u32]) {
        for &v in nodes {
            self.nodal[v as usize] = self.nodal_of(model, attributes, v);
            if self.decomposition.has_table() {
                self.types[v as usize] = self.type_of(attributes, v);
            }
        }
    }

    /// The population became the nodes `kept` (old ids, in order) and then
    /// those of `attributes` beyond them, which are computed.
    pub(crate) fn renumber(&mut self, model: &Model, attributes: &Attributes, kept: &[u32]) {
        let n = attributes.n_nodes();
        self.nodal = kept.iter().map(|&v| self.nodal[v as usize]).collect();
        self.nodal.resize(n, 0.0);
        if self.decomposition.has_table() {
            self.types = kept.iter().map(|&v| self.types[v as usize]).collect();
            self.types.resize(n, 0);
        }
        let added: Vec<u32> = (kept.len()..n).map(|v| v as u32).collect();
        self.refresh(model, attributes, &added);
    }

    /// The linear predictor of toggling `dyad`; `changes`, where the
    /// remainder's terms write their change statistics, has the model's
    /// length and is zero between calls.
    #[inline]
    pub(crate) fn eta(
        &self,
        model: &Model,
        view: &NetworkView<'_>,
        dyad: Dyad,
        is_edge: bool,
        changes: &mut [f64],
    ) -> f64 {
        let (i, j) = (dyad.low() as usize, dyad.high() as usize);
        let mut eta = self.constant + self.nodal[i] + self.nodal[j];
        if self.decomposition.has_table() {
            let t = self.n_types;
            eta += self.table[usize::from(self.types[i]) * t + usize::from(self.types[j])];
        }
        for &k in &self.residual {
            let (term, range) = model.term(k);
            let out = &mut changes[range.clone()];
            term.add_change(view, dyad, is_edge, out);
            eta += eta_from(0.0, out, &self.coefs.values()[range]);
            out.fill(0.0);
        }
        eta
    }
}

/// The ids in `attributes` of a decomposition's table attributes.
fn table_ids(
    decomposition: &EtaDecomposition,
    attributes: &Attributes,
) -> Result<Vec<CategoricalId>, Error> {
    decomposition
        .table
        .iter()
        .map(|a| attributes.get_categorical(&a.name).map(|c| c.id))
        .collect()
}

/// The [`EtaParts`] of a [`StergmModel`]: formation and, if any, persistence.
#[derive(Clone, Debug)]
pub(crate) struct StergmEtaParts {
    formation: EtaParts,
    persistence: Option<EtaParts>,
}

impl StergmEtaParts {
    /// The parts of `model` (built on `attributes`) with `coefs`.
    pub fn new(model: &StergmModel, coefs: &StergmCoefs, attributes: &Attributes) -> Self {
        let persistence = match (&model.persistence, coefs.persistence()) {
            (Some(m), Some(c)) => Some(EtaParts::new(m, attributes, c)),
            (None, None) => None,
            _ => unreachable!("StergmModel::coefs pairs them"),
        };
        Self {
            formation: EtaParts::new(&model.formation, attributes, coefs.formation()),
            persistence,
        }
    }

    /// Parts made otherwise ([`EtaParts::with_decomposition`]), for the
    /// formation model and the persistence model.
    #[cfg(test)]
    pub fn from_parts(formation: EtaParts, persistence: Option<EtaParts>) -> Self {
        Self {
            formation,
            persistence,
        }
    }

    /// The formation model's parts.
    pub fn formation(&self) -> &EtaParts {
        &self.formation
    }

    /// The persistence model's parts, if any.
    pub fn persistence(&self) -> Option<&EtaParts> {
        self.persistence.as_ref()
    }

    /// Each model's parts, with the model.
    pub(crate) fn each_with<'a>(
        &'a mut self,
        model: &'a StergmModel,
    ) -> impl Iterator<Item = (&'a mut EtaParts, &'a Model)> {
        std::iter::once(&mut self.formation)
            .chain(self.persistence.as_mut())
            .zip(model.models())
    }
}
