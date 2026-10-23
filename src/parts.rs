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
//!   statistics: the degree terms, `absdiff`, custom terms.
//!
//! A [`Plan`] says which part each term goes to. It depends on the model and on
//! which coefficients are -Inf, not on the population: it can be made from a
//! [`ModelSpec`](crate::ModelSpec) alone and serialized. [`Parts`] hold the
//! plan's values for a population and coefficients; building them costs
//! `O(n_nodes)` and a table of `types^2` cells.
//!
//! The stateless step ([`DynNet::step`](crate::DynNet::step)) builds the parts
//! at every call; a [`CompiledStergm`](crate::CompiledStergm) keeps them and
//! updates them in place. Either way the chains are those of the per-term
//! linear predictor (every term evaluated at every toggle), up to the order of
//! floating-point additions.

use crate::stergm::{Score, Toggle};
use crate::term::{Context, Split, Term};
use crate::{AttrId, Attributes, Coefs, Dyad, DynNet, Error, Model, StergmCoefs, StergmModel};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

/// The most node types of a table: beyond, the table terms go to the remainder
/// (a table has `MAX_TYPES^2` cells).
pub const MAX_TYPES: usize = 1024;

/// Where a term's contribution to the linear predictor comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize), serde(rename_all = "snake_case"))]
pub enum Part {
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
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize), serde(deny_unknown_fields))]
pub struct TableAttr {
    /// The attribute's name.
    pub name: String,
    /// Its number of levels.
    pub levels: u32,
}

/// Which part each term of a model goes to, and the node types of its table.
#[derive(Clone, Debug, PartialEq, Eq)]
#[cfg_attr(feature = "serde", derive(Serialize, Deserialize), serde(deny_unknown_fields))]
pub struct Plan {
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
                    if term.is_categorical() || values[range.clone()].iter().all(|v| v.is_finite()) =>
                {
                    Part::Nodal
                }
                Some(Split::Dyadic) if term.is_categorical() => Part::Table,
                _ => Part::Residual,
            })
            .collect();
        let mut ids: Vec<AttrId> = Vec::new();
        for (term, _) in model.terms.iter().zip(&parts).filter(|(_, p)| **p == Part::Table) {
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
            .map(|&id| TableAttr { name: attrs.name(id).to_owned(), levels: attrs.levels(id) })
            .collect();
        Self { parts, table }
    }

    /// Every term evaluated at each toggle: the per-term linear predictor.
    pub fn residual(model: &Model) -> Self {
        Self { parts: vec![Part::Residual; model.terms.len()], table: Vec::new() }
    }

    /// The number of node types, 0 without a table.
    pub fn n_types(&self) -> usize {
        if self.table.is_empty() { 0 } else { self.table.iter().map(|a| a.levels as usize).product() }
    }
}

/// The linear predictor of change statistics `changes` with coefficients
/// `theta`: -Inf if a -Inf coefficient's statistic changes, as [`Coefs::eta`].
fn eta_of(changes: &[f64], theta: &[f64]) -> f64 {
    let mut eta = 0.0;
    for (&c, &t) in changes.iter().zip(theta) {
        if c != 0.0 {
            if t == f64::NEG_INFINITY {
                return f64::NEG_INFINITY;
            }
            eta += t * c;
        }
    }
    eta
}

/// A model's [`Plan`] with its values for a population and coefficients.
#[derive(Clone, Debug)]
pub struct Parts {
    plan: Plan,
    // the plan's table attributes in the population's table
    ids: Vec<AttrId>,
    values: Vec<f64>,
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
    /// [`Plan::residual`].
    ///
    /// # Panics
    ///
    /// If `plan` does not have one part per term of `model`, or names an
    /// attribute `attrs` lacks.
    pub fn with_plan(plan: Plan, model: &Model, attrs: &Attributes, coefs: &Coefs) -> Self {
        assert_eq!(plan.parts.len(), model.terms.len(), "the plan has one part per term");
        let ids = plan.table.iter().map(|a| attrs.get(&a.name).expect("a table attribute").id).collect();
        let mut parts = Self {
            plan,
            ids,
            values: coefs.values().to_vec(),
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

    /// Parts computed elsewhere, checked against the plan of `model`, `attrs`
    /// and `coefs`: one nodal value and one type per node (no types without a
    /// table), types below the number of types, `types^2` table cells (row:
    /// the lower node's type), and no NaN or +Inf. Whether the values are the
    /// model's is the caller's responsibility.
    ///
    /// # Errors
    ///
    /// If a check fails.
    pub fn from_values(
        model: &Model,
        attrs: &Attributes,
        coefs: &Coefs,
        constant: f64,
        nodal: Vec<f64>,
        types: Vec<u16>,
        table: Vec<f64>,
    ) -> Result<Self, Error> {
        let plan = Plan::new(model, attrs, coefs);
        let (n, t) = (attrs.n_nodes(), plan.n_types());
        let invalid = |what| Err(Error::InvalidParts(what));
        if nodal.len() != n {
            return invalid("one nodal value per node");
        }
        if types.len() != if t == 0 { 0 } else { n } || types.iter().any(|&k| usize::from(k) >= t.max(1)) {
            return invalid("one type per node, below the number of types (none without a table)");
        }
        if table.len() != t * t {
            return invalid("types^2 table cells");
        }
        if std::iter::once(&constant).chain(&nodal).chain(&table).any(|v| v.is_nan() || *v == f64::INFINITY) {
            return invalid("no NaN or +Inf");
        }
        let ids = plan.table.iter().map(|a| attrs.get(&a.name).map(|c| c.id)).collect::<Result<_, _>>()?;
        Ok(Self { plan, ids, values: coefs.values().to_vec(), constant, nodal, types, table })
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

    /// The node types, one per node (empty without a table).
    pub fn types(&self) -> &[u16] {
        &self.types
    }

    /// `T`, by row: `table[k * n_types + l]` for a lower node of type k.
    pub fn table(&self) -> &[f64] {
        &self.table
    }

    fn terms_of<'m>(
        &'m self,
        model: &'m Model,
        part: Part,
    ) -> impl Iterator<Item = (&'m crate::term::AnyTerm, std::ops::Range<usize>)> {
        model
            .terms
            .iter()
            .zip(&model.ranges)
            .zip(&self.plan.parts)
            .filter(move |(_, p)| **p == part)
            .map(|((t, r), _)| (t, r.clone()))
    }

    fn compute_constant(&self, model: &Model, attrs: &Attributes) -> f64 {
        let synthetic = attrs.with_nodes(2, |_, _| 0);
        let ctx = Context { degrees: &[0, 0], attrs: &synthetic };
        let mut changes = vec![0.0; model.len()];
        self.terms_of(model, Part::Constant)
            .map(|(term, range)| {
                term.add_change(&ctx, Dyad::new(0, 1), false, &mut changes[range.clone()]);
                eta_of(&changes[range.clone()], &self.values[range])
            })
            .sum()
    }

    /// The table: for each pair of types, the table terms' linear predictor,
    /// on a population of two nodes of each type.
    fn compute_table(&self, model: &Model, attrs: &Attributes) -> Vec<f64> {
        let t = self.plan.n_types();
        if t == 0 {
            return Vec::new();
        }
        let radix: Vec<u32> = self.plan.table.iter().map(|a| a.levels).collect();
        // node k and node t + k have type k
        let decode = |id: AttrId, node: usize| -> u32 {
            let Some(m) = self.ids.iter().position(|&x| x == id) else { return 0 };
            let mut ty = (node % t) as u32;
            for &r in &radix[..m] {
                ty /= r;
            }
            ty % radix[m]
        };
        let synthetic = attrs.with_nodes(2 * t, decode);
        let zero = vec![0; 2 * t];
        let ctx = Context { degrees: &zero, attrs: &synthetic };
        let mut table = vec![0.0; t * t];
        let mut changes = vec![0.0; model.len()];
        for k in 0..t {
            for l in 0..t {
                let dyad = Dyad::new(k as u32, (t + l) as u32);
                let mut eta = 0.0;
                for (term, range) in self.terms_of(model, Part::Table) {
                    let out = &mut changes[range.clone()];
                    out.fill(0.0);
                    term.add_change(&ctx, dyad, false, out);
                    eta += eta_of(out, &self.values[range]);
                }
                table[k * t + l] = eta;
            }
        }
        table
    }

    /// The nodal value of `node`.
    fn nodal_of(&self, model: &Model, attrs: &Attributes, node: u32) -> f64 {
        self.terms_of(model, Part::Nodal)
            .map(|(term, range)| term.node_eta(attrs, &self.values[range], node))
            .sum()
    }

    /// The nodal values of every node, term by term (the sums of `nodal_of`, in
    /// the same order).
    fn all_nodal(&self, model: &Model, attrs: &Attributes) -> Vec<f64> {
        let mut nodal = vec![0.0; attrs.n_nodes()];
        for (term, range) in self.terms_of(model, Part::Nodal) {
            term.add_node_etas(attrs, &self.values[range], &mut nodal);
        }
        nodal
    }

    /// The type of `node`: its codes of the table's attributes, in mixed radix.
    fn type_of(&self, attrs: &Attributes, node: u32) -> u16 {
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
    pub(crate) fn reads(&self, model: &Model, id: AttrId) -> bool {
        self.ids.contains(&id) || self.terms_of(model, Part::Nodal).any(|(t, _)| t.attributes().contains(&id))
    }

    /// The coefficients.
    pub(crate) fn values(&self) -> &[f64] {
        &self.values
    }

    /// New coefficients (checked by the caller): the parts whose coefficients
    /// changed are recomputed.
    pub(crate) fn set_values(&mut self, model: &Model, attrs: &Attributes, values: &[f64]) {
        let mut changed = [false; 4];
        for (range, part) in model.ranges.iter().zip(&self.plan.parts) {
            if self.values[range.clone()] != values[range.clone()] {
                changed[*part as usize] = true;
            }
        }
        self.values.copy_from_slice(values);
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
            if !self.types.is_empty() {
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
        if !self.types.is_empty() {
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
        if !self.types.is_empty() {
            let t = self.plan.n_types();
            eta += self.table[usize::from(self.types[i]) * t + usize::from(self.types[j])];
        }
        for ((term, range), part) in model.terms.iter().zip(&model.ranges).zip(&self.plan.parts) {
            if *part != Part::Residual {
                continue;
            }
            let out = &mut scratch[range.clone()];
            term.add_change(ctx, dyad, is_edge, out);
            eta += eta_of(out, &self.values[range.clone()]);
            out.fill(0.0);
        }
        eta
    }
}

/// The [`Parts`] of a [`StergmModel`]: formation and, if any, persistence.
#[derive(Clone, Debug)]
pub struct StergmParts {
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
        Self { formation: Parts::new(&model.formation, attrs, coefs.formation()), persistence }
    }

    /// Parts made otherwise ([`Parts::with_plan`], [`Parts::from_values`]),
    /// for the formation model and the persistence model.
    pub fn from_parts(formation: Parts, persistence: Option<Parts>) -> Self {
        Self { formation, persistence }
    }

    /// The formation model's parts.
    pub fn formation(&self) -> &Parts {
        &self.formation
    }

    /// The persistence model's parts, if any.
    pub fn persistence(&self) -> Option<&Parts> {
        self.persistence.as_ref()
    }

    pub(crate) fn each_mut(&mut self) -> impl Iterator<Item = &mut Parts> {
        std::iter::once(&mut self.formation).chain(self.persistence.as_mut())
    }
}

/// [`Score`] from a STERGM's parts.
pub(crate) struct PartsScorer<'a> {
    model: &'a StergmModel,
    parts: &'a StergmParts,
    attrs: &'a Attributes,
    // zero between calls
    scratch: Vec<f64>,
}

impl<'a> PartsScorer<'a> {
    pub(crate) fn new(model: &'a StergmModel, parts: &'a StergmParts, attrs: &'a Attributes) -> Self {
        let len = model.formation.len().max(model.persistence.as_ref().map_or(0, Model::len));
        Self { model, parts, attrs, scratch: vec![0.0; len] }
    }
}

impl Score for PartsScorer<'_> {
    #[inline]
    fn score(&mut self, dn: &DynNet, toggle: &Toggle) -> f64 {
        let (model, parts, degrees) = match (&self.model.persistence, &self.parts.persistence) {
            (Some(m), Some(p)) if toggle.in_y0() => (m, p, dn.persistence_degrees()),
            (Some(_), Some(_)) => (&self.model.formation, &self.parts.formation, dn.formation_degrees()),
            _ => (
                &self.model.formation,
                &self.parts.formation,
                dn.network().degrees().expect("degrees tracked"),
            ),
        };
        let ctx = Context { degrees, attrs: self.attrs };
        let ip = parts.eta(model, &ctx, toggle.dyad, toggle.in_network, &mut self.scratch[..model.len()]);
        if toggle.in_network { -ip } else { ip }
    }
}
