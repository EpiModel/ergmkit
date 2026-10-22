//! Models compiled for a simulation: a toggle's linear predictor from parts
//! computed once, instead of every term's change statistics.
//!
//! The built-in dyad-independent terms split the linear predictor of a dyad
//! (see [`Split`]): a constant (`edges`), a value per node (`nodefactor`,
//! `nodecov`) and, for the categorical dyadic terms (`nodematch`, `nodemix`), a
//! value per pair of node types, a node's type being its codes of the
//! attributes those terms read. A [`CompiledStergm`] computes these parts when
//! it is built and keeps them up to date as the coefficients, the attributes
//! and the population change. A toggle then costs two node values, two type ids
//! and a table cell, plus the terms that cannot be precomputed (the degree
//! terms, `absdiff`), evaluated as in [`DynNet::step`]. The chains are the same,
//! up to the order of floating-point additions.
//!
//! What a compiled model fixes: its terms, its attributes and their levels, and
//! which coefficients are -Inf (structural zeros). What can change between
//! steps: the finite coefficients, the attributes' codes and values, the nodes
//! (deleted and added) and the network.

use crate::network::Network;
use crate::stergm::{Score, Toggle};
use crate::term::{Context, Split, Term};
use crate::{
    AttrColumn, AttrId, Attributes, DiscordTnt, Dyad, DynNet, Error, Model, Rng, StergmModel, TergmControl,
    TergmStop,
};

/// The most node types of a table: beyond, the table terms are evaluated per
/// toggle instead (a table has `MAX_TYPES^2` cells).
const MAX_TYPES: usize = 1024;

/// Where a term's contribution comes from.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Part {
    Constant,
    Nodal,
    Table,
    /// Evaluated per toggle, as in [`DynNet::step`].
    Residual,
}

/// The linear predictor of change statistics `changes` with coefficients
/// `theta`: -Inf if a -Inf coefficient's statistic changes, as [`Coefs::eta`](crate::Coefs::eta).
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

/// One model (formation or persistence), compiled for a population.
#[derive(Debug)]
struct Compiled {
    model: Model,
    parts: Vec<Part>,
    values: Vec<f64>,
    constant: f64,
    nodal: Vec<f64>,
    /// the attributes of the table terms, and their numbers of levels
    table_ids: Vec<AttrId>,
    radix: Vec<u32>,
    n_types: usize,
    types: Vec<u16>,
    table: Vec<f64>,
    /// zero between calls
    changes: Vec<f64>,
}

impl Compiled {
    fn new(model: Model, attrs: &Attributes, values: &[f64]) -> Self {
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
        let mut table_ids: Vec<AttrId> = Vec::new();
        for (term, _) in model.terms.iter().zip(&parts).filter(|(_, p)| **p == Part::Table) {
            for id in term.attributes() {
                if !table_ids.contains(&id) {
                    table_ids.push(id);
                }
            }
        }
        let radix: Vec<u32> = table_ids.iter().map(|&id| attrs.levels(id)).collect();
        let n_types = radix.iter().try_fold(1usize, |n, &r| n.checked_mul(r as usize)).unwrap_or(usize::MAX);
        if n_types > MAX_TYPES {
            for p in &mut parts {
                if *p == Part::Table {
                    *p = Part::Residual;
                }
            }
            table_ids.clear();
        }
        let n_types = if table_ids.is_empty() { 0 } else { n_types };
        let radix = if table_ids.is_empty() { Vec::new() } else { radix };
        let changes = vec![0.0; model.len()];
        let mut c = Self {
            model,
            parts,
            values: values.to_vec(),
            constant: 0.0,
            nodal: Vec::new(),
            table_ids,
            radix,
            n_types,
            types: Vec::new(),
            table: Vec::new(),
            changes,
        };
        c.compute_constant(attrs);
        c.compute_table(attrs);
        c.refresh_nodes(attrs);
        c
    }

    fn terms_of(&self, part: Part) -> impl Iterator<Item = (&crate::term::AnyTerm, std::ops::Range<usize>)> {
        self.model
            .terms
            .iter()
            .zip(&self.model.ranges)
            .zip(&self.parts)
            .filter(move |(_, p)| **p == part)
            .map(|((t, r), _)| (t, r.clone()))
    }

    fn compute_constant(&mut self, attrs: &Attributes) {
        let synthetic = attrs.with_nodes(2, |_, _| 0);
        let zero = [0, 0];
        let ctx = Context { degrees: &zero, attrs: &synthetic };
        let mut constant = 0.0;
        let mut changes = vec![0.0; self.model.len()];
        for (term, range) in self.terms_of(Part::Constant) {
            term.add_change(&ctx, Dyad::new(0, 1), false, &mut changes[range.clone()]);
            constant += eta_of(&changes[range.clone()], &self.values[range]);
        }
        self.constant = constant;
    }

    /// The type of node `node`: its codes of the table's attributes, in mixed radix.
    fn type_of(&self, attrs: &Attributes, node: u32) -> u16 {
        let mut t = 0u32;
        for (&id, &r) in self.table_ids.iter().zip(&self.radix).rev() {
            t = t * r + attrs.code(id, node);
        }
        t as u16
    }

    /// The table: for each pair of types, the table terms' linear predictor, on
    /// a population of two nodes of each type.
    fn compute_table(&mut self, attrs: &Attributes) {
        let t = self.n_types;
        if t == 0 {
            self.table.clear();
            return;
        }
        // node k and node t + k have type k
        let decode = |id: AttrId, node: usize| -> u32 {
            let Some(m) = self.table_ids.iter().position(|&x| x == id) else { return 0 };
            let mut ty = (node % t) as u32;
            for &r in &self.radix[..m] {
                ty /= r;
            }
            ty % self.radix[m]
        };
        let synthetic = attrs.with_nodes(2 * t, decode);
        let zero = vec![0; 2 * t];
        let ctx = Context { degrees: &zero, attrs: &synthetic };
        let mut table = vec![0.0; t * t];
        let mut changes = vec![0.0; self.model.len()];
        for k in 0..t {
            for l in 0..t {
                let dyad = Dyad::new(k as u32, (t + l) as u32);
                let mut eta = 0.0;
                for (term, range) in self.terms_of(Part::Table) {
                    let out = &mut changes[range.clone()];
                    out.fill(0.0);
                    term.add_change(&ctx, dyad, false, out);
                    eta += eta_of(out, &self.values[range]);
                }
                table[k * t + l] = eta;
            }
        }
        self.table = table;
    }

    fn nodal_of(&self, attrs: &Attributes, node: u32) -> f64 {
        let mut a = 0.0;
        for (term, range) in self.terms_of(Part::Nodal) {
            a += term.node_eta(attrs, &self.values[range], node);
        }
        a
    }

    /// The nodal values of every node, term by term (the sums of `nodal_of`, in
    /// the same order).
    fn all_nodal(&self, attrs: &Attributes) -> Vec<f64> {
        let mut nodal = vec![0.0; attrs.n_nodes()];
        for (term, range) in self.terms_of(Part::Nodal) {
            term.add_node_etas(attrs, &self.values[range], &mut nodal);
        }
        nodal
    }

    /// The nodal values and types of every node.
    fn refresh_nodes(&mut self, attrs: &Attributes) {
        self.nodal = self.all_nodal(attrs);
        self.types = if self.n_types == 0 {
            Vec::new()
        } else {
            // `type_of`, attribute by attribute
            let mut types = vec![0u32; attrs.n_nodes()];
            for (&id, &r) in self.table_ids.iter().zip(&self.radix).rev() {
                for (t, &c) in types.iter_mut().zip(attrs.codes(id)) {
                    *t = *t * r + c;
                }
            }
            types.into_iter().map(|t| t as u16).collect()
        };
    }

    /// The nodal values and types of `nodes`.
    fn refresh(&mut self, attrs: &Attributes, nodes: &[u32]) {
        for &v in nodes {
            self.nodal[v as usize] = self.nodal_of(attrs, v);
            if self.n_types > 0 {
                self.types[v as usize] = self.type_of(attrs, v);
            }
        }
    }

    /// New coefficients: the parts whose coefficients changed are recomputed.
    fn set_values(&mut self, attrs: &Attributes, values: &[f64]) {
        let mut changed = [false; 4];
        for (range, part) in self.model.ranges.iter().zip(&self.parts) {
            if self.values[range.clone()] != values[range.clone()] {
                changed[*part as usize] = true;
            }
        }
        self.values.copy_from_slice(values);
        if changed[Part::Constant as usize] {
            self.compute_constant(attrs);
        }
        if changed[Part::Table as usize] {
            self.compute_table(attrs);
        }
        if changed[Part::Nodal as usize] {
            self.nodal = self.all_nodal(attrs);
        }
    }

    /// Whether a nodal or table term reads the categorical column `id`.
    fn reads(&self, id: AttrId) -> bool {
        self.table_ids.contains(&id) || self.terms_of(Part::Nodal).any(|(t, _)| t.attributes().contains(&id))
    }

    /// The linear predictor of toggling `dyad`.
    #[inline]
    fn eta(&mut self, ctx: &Context<'_>, dyad: Dyad, is_edge: bool) -> f64 {
        let (i, j) = (dyad.low() as usize, dyad.high() as usize);
        let mut eta = self.constant + self.nodal[i] + self.nodal[j];
        if self.n_types > 0 {
            eta += self.table[self.types[i] as usize * self.n_types + self.types[j] as usize];
        }
        for ((term, range), part) in self.model.terms.iter().zip(&self.model.ranges).zip(&self.parts) {
            if *part != Part::Residual {
                continue;
            }
            let out = &mut self.changes[range.clone()];
            term.add_change(ctx, dyad, is_edge, out);
            eta += eta_of(out, &self.values[range.clone()]);
            out.fill(0.0);
        }
        eta
    }
}

/// [`Score`] from compiled models.
struct CompiledScorer<'a> {
    formation: &'a mut Compiled,
    persistence: Option<&'a mut Compiled>,
    attrs: &'a Attributes,
}

impl Score for CompiledScorer<'_> {
    #[inline]
    fn score(&mut self, dn: &DynNet, toggle: &Toggle) -> f64 {
        let ip = match &mut self.persistence {
            Some(p) if toggle.in_y0() => {
                let ctx = Context { degrees: dn.persistence_degrees(), attrs: self.attrs };
                p.eta(&ctx, toggle.dyad, toggle.in_network)
            }
            Some(_) => {
                let ctx = Context { degrees: dn.formation_degrees(), attrs: self.attrs };
                self.formation.eta(&ctx, toggle.dyad, toggle.in_network)
            }
            None => {
                let degrees = dn.network().degrees().expect("degrees tracked");
                self.formation.eta(&Context { degrees, attrs: self.attrs }, toggle.dyad, toggle.in_network)
            }
        };
        if toggle.in_network { -ip } else { ip }
    }
}

/// A STERGM compiled for a simulation: the models, their coefficients and
/// attributes, the network and the step's controls, kept from step to step.
#[derive(Debug)]
pub struct CompiledStergm {
    formation: Compiled,
    persistence: Option<Compiled>,
    attrs: Attributes,
    dn: DynNet,
    proposal: DiscordTnt,
    stop: TergmStop,
}

impl CompiledStergm {
    /// A compiled STERGM on the network of `edges` (`attrs.n_nodes()` nodes).
    ///
    /// # Errors
    ///
    /// As [`StergmModel::coefs`], [`TergmStop::new`] and [`DiscordTnt::new`].
    pub fn new(
        model: StergmModel,
        attrs: Attributes,
        formation: &[f64],
        persistence: Option<&[f64]>,
        control: TergmControl,
        discordance_fraction: f64,
        edges: impl IntoIterator<Item = Dyad>,
    ) -> Result<Self, Error> {
        model.coefs(formation, persistence)?;
        let proposal = DiscordTnt::new(discordance_fraction)?;
        let stop = TergmStop::new(control)?;
        let dn = DynNet::new(attrs.n_nodes() as u32, edges);
        let StergmModel { formation: fm, persistence: pm } = model;
        let formation = Compiled::new(fm, &attrs, formation);
        let persistence = match (pm, persistence) {
            (Some(pm), Some(values)) => Some(Compiled::new(pm, &attrs, values)),
            _ => None,
        };
        Ok(Self { formation, persistence, attrs, dn, proposal, stop })
    }

    /// New coefficients: the parts whose coefficients changed are recomputed
    /// (only the constant, if only `edges` moved).
    ///
    /// # Errors
    ///
    /// If their numbers differ from the models', one is NaN or +Inf, or which
    /// ones are -Inf changed (then nothing changes).
    pub fn set_coefs(&mut self, formation: &[f64], persistence: Option<&[f64]>) -> Result<(), Error> {
        let check = |c: &Compiled, values: &[f64]| -> Result<(), Error> {
            crate::Coefs::new(&c.model, values)?;
            let zeros = |v: &[f64]| v.iter().map(|&x| x == f64::NEG_INFINITY).collect::<Vec<_>>();
            if zeros(&c.values) == zeros(values) {
                Ok(())
            } else {
                Err(Error::InvalidControl(
                    "compiled model: the structural zeros (-Inf coefficients) are fixed",
                ))
            }
        };
        check(&self.formation, formation)?;
        match (&self.persistence, persistence) {
            (Some(p), Some(values)) => check(p, values)?,
            (None, None) => {}
            _ => return Err(Error::PersistenceMismatch),
        }
        self.formation.set_values(&self.attrs, formation);
        if let (Some(p), Some(values)) = (&mut self.persistence, persistence) {
            p.set_values(&self.attrs, values);
        }
        Ok(())
    }

    /// New codes for the categorical attribute `name` (every node); the nodes
    /// whose code changed are updated.
    ///
    /// # Errors
    ///
    /// As [`Attributes::get`] and [`Attributes::set_codes`].
    pub fn set_codes(&mut self, name: &str, codes: Vec<u32>) -> Result<(), Error> {
        let attr = self.attrs.get(name)?;
        let old = self.attrs.codes(attr.id).to_vec();
        self.attrs.set_codes(attr, codes)?;
        let new = self.attrs.codes(attr.id);
        let changed: Vec<u32> = (0..old.len()).filter(|&v| old[v] != new[v]).map(|v| v as u32).collect();
        for c in std::iter::once(&mut self.formation).chain(self.persistence.as_mut()) {
            if c.reads(attr.id) {
                c.refresh(&self.attrs, &changed);
            }
        }
        Ok(())
    }

    /// New codes for some nodes (`nodes`, `codes`) of the categorical attribute
    /// `name`: the update of [`set_codes`](Self::set_codes) without passing every
    /// node.
    ///
    /// # Errors
    ///
    /// As [`Attributes::get`] and [`Attributes::set_codes_at`].
    pub fn update_codes(&mut self, name: &str, nodes: &[u32], codes: &[u32]) -> Result<(), Error> {
        let attr = self.attrs.get(name)?;
        self.attrs.set_codes_at(attr, nodes, codes)?;
        for c in std::iter::once(&mut self.formation).chain(self.persistence.as_mut()) {
            if c.reads(attr.id) {
                c.refresh(&self.attrs, nodes);
            }
        }
        Ok(())
    }

    /// New values for the numeric attribute `name` (every node).
    ///
    /// # Errors
    ///
    /// As [`Attributes::insert_numeric`].
    pub fn set_values(&mut self, name: &str, values: Vec<f64>) -> Result<(), Error> {
        self.attrs.get_numeric(name)?;
        self.attrs.insert_numeric(name, values)?;
        for c in std::iter::once(&mut self.formation).chain(self.persistence.as_mut()) {
            c.refresh_nodes(&self.attrs);
        }
        Ok(())
    }

    /// Deletes nodes, their edges with them; the other ids shift down to stay
    /// contiguous (see [`DynNet::delete_nodes`]).
    ///
    /// # Errors
    ///
    /// If an id is outside the population or repeated (then nothing changes).
    pub fn delete_nodes(&mut self, ids: &[u32]) -> Result<(), Error> {
        self.dn.delete_nodes(ids)?;
        let mut gone = vec![false; self.attrs.n_nodes()];
        for &id in ids {
            gone[id as usize] = true;
        }
        let kept: Vec<u32> = (0..gone.len()).filter(|&v| !gone[v]).map(|v| v as u32).collect();
        self.attrs = self.attrs.subset(&kept);
        for c in std::iter::once(&mut self.formation).chain(self.persistence.as_mut()) {
            c.nodal = kept.iter().map(|&v| c.nodal[v as usize]).collect();
            if c.n_types > 0 {
                c.types = kept.iter().map(|&v| c.types[v as usize]).collect();
            }
        }
        Ok(())
    }

    /// Adds `n_new` nodes without edges: per attribute, in the table's order
    /// (the categorical columns, then the numeric ones), the new nodes' codes
    /// or values.
    ///
    /// # Errors
    ///
    /// As [`Attributes::push_nodes`], or a column of the wrong kind.
    pub fn add_nodes(&mut self, n_new: usize, columns: Vec<AttrColumn>) -> Result<(), Error> {
        let (mut codes, mut values) = (Vec::new(), Vec::new());
        for column in columns {
            match column {
                AttrColumn::Codes(c) if values.is_empty() => codes.push(c),
                AttrColumn::Values(v) => values.push(v),
                AttrColumn::Codes(_) => {
                    return Err(Error::InvalidControl("add_nodes: the categorical columns come first"));
                }
            }
        }
        let n_old = self.attrs.n_nodes();
        self.attrs.push_nodes(n_new, &codes, &values)?;
        self.dn.add_nodes(n_new as u32);
        let added: Vec<u32> = (n_old..n_old + n_new).map(|v| v as u32).collect();
        for c in std::iter::once(&mut self.formation).chain(self.persistence.as_mut()) {
            c.nodal.resize(n_old + n_new, 0.0);
            if c.n_types > 0 {
                c.types.resize(n_old + n_new, 0);
            }
            c.refresh(&self.attrs, &added);
        }
        Ok(())
    }

    /// Departures (`deleted`, as [`delete_nodes`](Self::delete_nodes)), then
    /// `n_added` arrivals (`added`, as [`add_nodes`](Self::add_nodes)), then the network
    /// of `edges` (distinct dyads, on the new population): one rebuild of the
    /// network, where the three calls make two.
    ///
    /// # Errors
    ///
    /// As [`delete_nodes`](Self::delete_nodes) and [`add_nodes`](Self::add_nodes)
    /// (then nothing changes).
    pub fn rebuild(
        &mut self,
        deleted: &[u32],
        n_added: usize,
        added: Vec<AttrColumn>,
        edges: impl IntoIterator<Item = Dyad>,
    ) -> Result<(), Error> {
        let n = self.attrs.n_nodes();
        let mut gone = vec![false; n];
        for &id in deleted {
            if id as usize >= n || gone[id as usize] {
                return Err(Error::InvalidNode(id));
            }
            gone[id as usize] = true;
        }
        let (mut codes, mut values) = (Vec::new(), Vec::new());
        for column in added {
            match column {
                AttrColumn::Codes(c) if values.is_empty() => codes.push(c),
                AttrColumn::Values(v) => values.push(v),
                AttrColumn::Codes(_) => {
                    return Err(Error::InvalidControl("rebuild: the categorical columns come first"));
                }
            }
        }
        let kept: Vec<u32> = (0..n).filter(|&v| !gone[v]).map(|v| v as u32).collect();
        let mut attrs = self.attrs.subset(&kept);
        attrs.push_nodes(n_added, &codes, &values)?;
        let n_kept = kept.len();
        let added: Vec<u32> = (n_kept..attrs.n_nodes()).map(|v| v as u32).collect();
        self.attrs = attrs;
        for c in std::iter::once(&mut self.formation).chain(self.persistence.as_mut()) {
            c.nodal = kept.iter().map(|&v| c.nodal[v as usize]).collect();
            c.nodal.resize(self.attrs.n_nodes(), 0.0);
            if c.n_types > 0 {
                c.types = kept.iter().map(|&v| c.types[v as usize]).collect();
                c.types.resize(self.attrs.n_nodes(), 0);
            }
            c.refresh(&self.attrs, &added);
        }
        self.dn = DynNet::new(self.attrs.n_nodes() as u32, edges);
        Ok(())
    }

    /// Replaces the network with the edges `edges` (distinct dyads).
    pub fn set_edges(&mut self, edges: impl IntoIterator<Item = Dyad>) {
        self.dn = DynNet::new(self.attrs.n_nodes() as u32, edges);
    }

    /// Makes the network's edges `edges` with as few changes as possible (see
    /// [`DynNet::sync_edges`]); returns the numbers removed and added.
    pub fn sync_edges(&mut self, edges: &[Dyad]) -> (usize, usize) {
        self.dn.sync_edges(edges)
    }

    /// One time step: returns the number of MH proposals.
    pub fn step(&mut self, rng: &mut Rng) -> u32 {
        let mut scorer = CompiledScorer {
            formation: &mut self.formation,
            persistence: self.persistence.as_mut(),
            attrs: &self.attrs,
        };
        self.dn.step_scored(&mut scorer, &self.proposal, &mut self.stop, rng)
    }

    /// The network.
    pub fn network(&self) -> &Network {
        self.dn.network()
    }

    /// The attributes.
    pub fn attributes(&self) -> &Attributes {
        &self.attrs
    }

    /// The number of node types of the formation and persistence tables (0 for
    /// none).
    pub fn n_types(&self) -> (usize, usize) {
        (self.formation.n_types, self.persistence.as_ref().map_or(0, |p| p.n_types))
    }
}
