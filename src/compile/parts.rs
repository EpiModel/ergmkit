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
//! A [`Plan`] says which part each term goes to. It depends on the model and on
//! which coefficients are -Inf, not on the population. [`Parts`] hold the
//! plan's values for a population and coefficients; building them costs
//! `O(n_nodes)` and a table of `types^2` cells.
//!
//! A [`CompiledStergm`](crate::CompiledStergm) builds the parts once and
//! updates them in place as coefficients, attributes and the population
//! change. The chains are those of the per-term linear predictor
//! (`Plan::residual`: every term evaluated at every toggle). The two sum in
//! different orders, so they could in principle differ in the last bit; no
//! test or benchmark chain ever has.

use crate::compile::pair::NodePair;
use crate::compile::term::{Context, Split, Term};
use crate::engine::Toggle;
use crate::math::eta_from;
use crate::{Attributes, CatId, Coefs, Dyad, DynNet, Error, Model, StergmCoefs, StergmModel};

/// The most node types of a table: beyond, the table terms go to the remainder
/// (a table has `MAX_TYPES^2` cells).
pub(crate) const MAX_TYPES: usize = 1024;

/// Where a term's contribution to the linear predictor comes from.
///
/// It follows from the term's [`Split`], which is the term's alone: a
/// [`Split::Dyadic`] term goes to the [`Table`](Part::Table) if categorical,
/// to the [`Residual`](Part::Residual) if not (`absdiff`).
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
pub(crate) struct TableAttr {
    /// The attribute's name.
    pub name: String,
    /// Its number of levels.
    pub levels: u32,
}

/// Which part each term of a model goes to, and the node types of its table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct Plan {
    /// One per term, in the model's order.
    pub parts: Vec<Part>,
    /// The attributes of the table terms. A node's type is
    /// `sum_k code_k * prod_{l < k} levels_l`: the first attribute varies
    /// fastest. Empty without a table.
    pub table: Vec<TableAttr>,
}

impl Plan {
    /// The plan of `model` on the attributes of `attrs` (their levels and
    /// names), with `coefs` (which ones are -Inf).
    pub fn new(model: &Model, attrs: &Attributes, coefs: &Coefs) -> Self {
        let values = coefs.values();
        let mut parts: Vec<Part> = model
            .terms
            .iter()
            .zip(&model.ranges)
            .map(|(term, range)| match term.split() {
                Some(Split::Constant) => Part::Constant,
                // a numeric nodal term at -Inf would give -Inf * 0 at a node of value 0
                Some(Split::Nodal)
                    if term.is_categorical()
                        || values[range.clone()].iter().all(|v| v.is_finite()) =>
                {
                    Part::Nodal
                }
                Some(Split::Dyadic) if term.is_categorical() => Part::Table,
                _ => Part::Residual,
            })
            .collect();
        let mut ids: Vec<CatId> = Vec::new();
        for (term, _) in model
            .terms
            .iter()
            .zip(&parts)
            .filter(|(_, p)| **p == Part::Table)
        {
            for id in term.attributes() {
                if !ids.contains(&id) {
                    ids.push(id);
                }
            }
        }
        let n_types = ids
            .iter()
            .try_fold(1usize, |n, &id| n.checked_mul(attrs.levels(id) as usize))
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
            .map(|&id| TableAttr {
                name: attrs.name(id).to_owned(),
                levels: attrs.levels(id),
            })
            .collect();
        Self { parts, table }
    }

    /// Every term evaluated at each toggle: the per-term linear predictor.
    #[cfg(test)]
    pub fn residual(model: &Model) -> Self {
        Self {
            parts: vec![Part::Residual; model.terms.len()],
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
    /// node's type (`Parts::type_of`), the first attribute varying fastest.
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

/// A model's [`Plan`] with its values for a population and coefficients.
#[derive(Clone, Debug)]
pub(crate) struct Parts {
    plan: Plan,
    // the plan's table attributes in the population's table
    ids: Vec<CatId>,
    coefs: Coefs,
    constant: f64,
    nodal: Vec<f64>,
    types: Vec<u16>,
    table: Vec<f64>,
}

impl Parts {
    /// The parts of `model` (built on `attrs`) with `coefs`.
    pub fn new(model: &Model, attrs: &Attributes, coefs: &Coefs) -> Self {
        Self::with_plan(Plan::new(model, attrs, coefs), model, attrs, coefs)
    }

    /// The parts of `plan`: [`new`](Self::new) with another plan, such as
    /// `Plan::residual`.
    ///
    /// # Panics
    ///
    /// If `plan` does not have one part per term of `model`, or names an
    /// attribute `attrs` lacks.
    pub fn with_plan(plan: Plan, model: &Model, attrs: &Attributes, coefs: &Coefs) -> Self {
        assert_eq!(
            plan.parts.len(),
            model.terms.len(),
            "the plan has one part per term"
        );
        let ids = table_ids(&plan, attrs).expect("the table's attributes");
        let mut parts = Self {
            plan,
            ids,
            coefs: coefs.clone(),
            constant: 0.0,
            nodal: Vec::new(),
            types: Vec::new(),
            table: Vec::new(),
        };
        parts.constant = parts.compute_constant(model, attrs);
        parts.table = parts.compute_table(model, attrs);
        parts.nodal = parts.all_nodal(model, attrs);
        parts.types = parts.all_types(attrs);
        parts
    }

    /// The plan.
    pub fn plan(&self) -> &Plan {
        &self.plan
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

    /// The terms of `model` that go to `part`, with the positions of their
    /// statistics.
    pub(crate) fn terms_of<'m>(
        &'m self,
        model: &'m Model,
        part: Part,
    ) -> impl Iterator<Item = (&'m crate::compile::term::AnyTerm, std::ops::Range<usize>)> {
        model
            .terms_with_ranges()
            .zip(&self.plan.parts)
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
    fn compute_constant(&self, model: &Model, attrs: &Attributes) -> f64 {
        let mut changes = vec![0.0; model.len()];
        self.pair_eta(model, Part::Constant, &NodePair::new(attrs), &mut changes)
    }

    /// `T`: for each pair of types, the table terms' linear predictor at a
    /// dyad between two nodes of these types.
    fn compute_table(&self, model: &Model, attrs: &Attributes) -> Vec<f64> {
        let t = self.plan.n_types();
        let codes: Vec<Vec<u32>> = (0..t).map(|k| self.plan.codes_of_type(k)).collect();
        let mut pair = NodePair::new(attrs);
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
    fn nodal_of(&self, model: &Model, attrs: &Attributes, node: u32) -> f64 {
        let mut a = 0.0;
        for (term, range) in self.terms_of(model, Part::Nodal) {
            a += term.node_eta(attrs, &self.coefs.values()[range], node);
        }
        a
    }

    /// The nodal values of every node, term by term (the sums of `nodal_of`, in
    /// the same order).
    fn all_nodal(&self, model: &Model, attrs: &Attributes) -> Vec<f64> {
        let mut nodal = vec![0.0; attrs.n_nodes()];
        for (term, range) in self.terms_of(model, Part::Nodal) {
            term.add_node_etas(attrs, &self.coefs.values()[range], &mut nodal);
        }
        nodal
    }

    /// The type of `node`: its codes of the table's attributes, in mixed radix
    /// (the inverse of [`Plan::codes_of_type`]).
    pub(crate) fn type_of(&self, attrs: &Attributes, node: u32) -> u16 {
        let mut t = 0u32;
        for (&id, a) in self.ids.iter().zip(&self.plan.table).rev() {
            t = t * a.levels + attrs.code(id, node);
        }
        t as u16
    }

    /// The types of every node, attribute by attribute (`type_of`).
    fn all_types(&self, attrs: &Attributes) -> Vec<u16> {
        if self.ids.is_empty() {
            return Vec::new();
        }
        let mut types = vec![0u32; attrs.n_nodes()];
        for (&id, a) in self.ids.iter().zip(&self.plan.table).rev() {
            for (t, &c) in types.iter_mut().zip(attrs.codes(id)) {
                *t = *t * a.levels + c;
            }
        }
        types.into_iter().map(|t| t as u16).collect()
    }

    /// Whether a nodal or table term reads the categorical column `id`.
    pub(crate) fn reads(&self, model: &Model, id: CatId) -> bool {
        self.ids.contains(&id)
            || self
                .terms_of(model, Part::Nodal)
                .any(|(t, _)| t.attributes().contains(&id))
    }

    /// The coefficients.
    pub(crate) fn coefs(&self) -> &Coefs {
        &self.coefs
    }

    /// New coefficients (of the same model): the parts whose coefficients
    /// changed are recomputed.
    pub(crate) fn set_coefs(&mut self, model: &Model, attrs: &Attributes, coefs: &Coefs) {
        let mut changed = [false; 4];
        for (range, part) in model.ranges.iter().zip(&self.plan.parts) {
            if self.coefs.values()[range.clone()] != coefs.values()[range.clone()] {
                changed[*part as usize] = true;
            }
        }
        self.coefs = coefs.clone();
        if changed[Part::Constant as usize] {
            self.constant = self.compute_constant(model, attrs);
        }
        if changed[Part::Table as usize] {
            self.table = self.compute_table(model, attrs);
        }
        if changed[Part::Nodal as usize] {
            self.nodal = self.all_nodal(model, attrs);
        }
    }

    /// The nodal values and types of every node, after attributes changed.
    pub(crate) fn refresh_all(&mut self, model: &Model, attrs: &Attributes) {
        self.nodal = self.all_nodal(model, attrs);
        self.types = self.all_types(attrs);
    }

    /// The nodal values and types of `nodes`, after their attributes changed.
    pub(crate) fn refresh(&mut self, model: &Model, attrs: &Attributes, nodes: &[u32]) {
        for &v in nodes {
            self.nodal[v as usize] = self.nodal_of(model, attrs, v);
            if self.plan.has_table() {
                self.types[v as usize] = self.type_of(attrs, v);
            }
        }
    }

    /// The population became the nodes `kept` (old ids, in order) and then
    /// those of `attrs` beyond them, which are computed.
    pub(crate) fn renumber(&mut self, model: &Model, attrs: &Attributes, kept: &[u32]) {
        let n = attrs.n_nodes();
        self.nodal = kept.iter().map(|&v| self.nodal[v as usize]).collect();
        self.nodal.resize(n, 0.0);
        if self.plan.has_table() {
            self.types = kept.iter().map(|&v| self.types[v as usize]).collect();
            self.types.resize(n, 0);
        }
        let added: Vec<u32> = (kept.len()..n).map(|v| v as u32).collect();
        self.refresh(model, attrs, &added);
    }

    /// The linear predictor of toggling `dyad`; `scratch` has the model's
    /// length and is zero between calls.
    #[inline]
    pub(crate) fn eta(
        &self,
        model: &Model,
        ctx: &Context<'_>,
        dyad: Dyad,
        is_edge: bool,
        scratch: &mut [f64],
    ) -> f64 {
        let (i, j) = (dyad.low() as usize, dyad.high() as usize);
        let mut eta = self.constant + self.nodal[i] + self.nodal[j];
        if self.plan.has_table() {
            let t = self.plan.n_types();
            eta += self.table[usize::from(self.types[i]) * t + usize::from(self.types[j])];
        }
        for (term, range) in self.terms_of(model, Part::Residual) {
            let out = &mut scratch[range.clone()];
            term.add_change(ctx, dyad, is_edge, out);
            eta += eta_from(0.0, out, &self.coefs.values()[range]);
            out.fill(0.0);
        }
        eta
    }
}

/// The ids in `attrs` of a plan's table attributes.
fn table_ids(plan: &Plan, attrs: &Attributes) -> Result<Vec<CatId>, Error> {
    plan.table
        .iter()
        .map(|a| attrs.get_categorical(&a.name).map(|c| c.id))
        .collect()
}

/// The [`Parts`] of a [`StergmModel`]: formation and, if any, persistence.
#[derive(Clone, Debug)]
pub(crate) struct StergmParts {
    formation: Parts,
    persistence: Option<Parts>,
}

impl StergmParts {
    /// The parts of `model` (built on `attrs`) with `coefs`.
    pub fn new(model: &StergmModel, coefs: &StergmCoefs, attrs: &Attributes) -> Self {
        let persistence = match (&model.persistence, coefs.persistence()) {
            (Some(m), Some(c)) => Some(Parts::new(m, attrs, c)),
            _ => None,
        };
        Self {
            formation: Parts::new(&model.formation, attrs, coefs.formation()),
            persistence,
        }
    }

    /// Parts made otherwise ([`Parts::with_plan`]), for the formation model
    /// and the persistence model.
    #[cfg(test)]
    pub fn from_parts(formation: Parts, persistence: Option<Parts>) -> Self {
        Self {
            formation,
            persistence,
        }
    }

    /// The formation model's parts.
    pub fn formation(&self) -> &Parts {
        &self.formation
    }

    /// The persistence model's parts, if any.
    pub fn persistence(&self) -> Option<&Parts> {
        self.persistence.as_ref()
    }

    /// Each model's parts, with the model.
    pub(crate) fn each_with<'a>(
        &'a mut self,
        model: &'a StergmModel,
    ) -> impl Iterator<Item = (&'a mut Parts, &'a Model)> {
        std::iter::once(&mut self.formation)
            .chain(self.persistence.as_mut())
            .zip(model.models())
    }
}

/// The log acceptance odds of a toggle, before its proposal ratio, from a
/// STERGM's parts: the linear predictor of its change statistics, on y & y0
/// with the persistence model for a dyad of y0, on y | y0 with the formation
/// model otherwise (on y without persistence), negated when it removes an
/// edge.
pub(crate) struct PartsScorer<'a> {
    model: &'a StergmModel,
    parts: &'a StergmParts,
    attrs: &'a Attributes,
    // zero between calls
    scratch: Vec<f64>,
}

impl<'a> PartsScorer<'a> {
    pub(crate) fn new(
        model: &'a StergmModel,
        parts: &'a StergmParts,
        attrs: &'a Attributes,
    ) -> Self {
        let len = model
            .formation
            .len()
            .max(model.persistence.as_ref().map_or(0, Model::len));
        Self {
            model,
            parts,
            attrs,
            scratch: vec![0.0; len],
        }
    }
}

impl PartsScorer<'_> {
    /// The log odds of `toggle` on `dn`.
    #[inline]
    pub(crate) fn score(&mut self, dn: &DynNet, toggle: &Toggle) -> f64 {
        let (model, parts, degrees) = match (&self.model.persistence, &self.parts.persistence) {
            (Some(m), Some(p)) if toggle.in_y0() => (m, p, dn.persistence_degrees()),
            (Some(_), Some(_)) => (
                &self.model.formation,
                &self.parts.formation,
                dn.formation_degrees(),
            ),
            _ => (
                &self.model.formation,
                &self.parts.formation,
                dn.network().degrees().expect("degrees tracked"),
            ),
        };
        let ctx = Context {
            degrees,
            attrs: self.attrs,
        };
        let ip = parts.eta(
            model,
            &ctx,
            toggle.dyad,
            toggle.in_network,
            &mut self.scratch[..model.len()],
        );
        if toggle.in_network { -ip } else { ip }
    }
}
