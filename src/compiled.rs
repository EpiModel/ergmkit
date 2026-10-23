//! A STERGM compiled for a simulation and kept from step to step.
//!
//! A [`CompiledStergm`] holds its models' [`Parts`](crate::Parts) and keeps
//! them up to date as the coefficients, the attributes and the population
//! change, instead of building them at every step as the stateless step does
//! ([`DynNet::step`]). The chains are the same.
//!
//! What a compiled model fixes: its terms, its attributes and their levels, and
//! which coefficients are -Inf (structural zeros). What can change between
//! steps: the finite coefficients, the attributes' codes and values, the nodes
//! (deleted and added) and the network.

use crate::network::Network;
use crate::parts::{PartsScorer, StergmParts};
use crate::{
    AnyStop, AttrColumn, AttrId, Attributes, DiscordTnt, Dyad, DynNet, Error, Rng, StergmModel, StopControl,
};

/// A STERGM compiled for a simulation: the models, their parts, the
/// attributes, the network and the step's controls, kept from step to step.
#[derive(Debug)]
pub struct CompiledStergm {
    model: StergmModel,
    parts: StergmParts,
    attrs: Attributes,
    dn: DynNet,
    proposal: DiscordTnt,
    stop: AnyStop,
    separable: bool,
}

/// Attribute columns as codes (categorical) and values (numeric).
type Columns = (Vec<Vec<u32>>, Vec<Vec<f64>>);

/// Arrivals' columns in the table's order: the categorical ones (codes), then
/// the numeric ones (values).
fn split_columns(columns: Vec<AttrColumn>) -> Result<Columns, Error> {
    let (mut codes, mut values) = (Vec::new(), Vec::new());
    for column in columns {
        match column {
            AttrColumn::Codes(c) if values.is_empty() => codes.push(c),
            AttrColumn::Values(v) => values.push(v),
            AttrColumn::Codes(_) => return Err(Error::InvalidControl("the categorical columns come first")),
        }
    }
    Ok((codes, values))
}

/// The nodes of `0..n` other than `deleted`, in order.
fn kept_nodes(n: usize, deleted: &[u32]) -> Result<Vec<u32>, Error> {
    let mut gone = vec![false; n];
    for &id in deleted {
        if id as usize >= n || gone[id as usize] {
            return Err(Error::InvalidNode(id));
        }
        gone[id as usize] = true;
    }
    Ok((0..n).filter(|&v| !gone[v]).map(|v| v as u32).collect())
}

impl CompiledStergm {
    /// A compiled STERGM on the network of `edges` (`attrs.n_nodes()` nodes):
    /// tergm's step (`DynNet::step`), the number of proposals per step from
    /// `control` (a [`TergmControl`](crate::TergmControl) for tergm's rule).
    ///
    /// # Errors
    ///
    /// As [`StergmModel::coefs`], [`AnyStop::new`] and [`DiscordTnt::new`].
    pub fn new(
        model: StergmModel,
        attrs: Attributes,
        formation: &[f64],
        persistence: Option<&[f64]>,
        control: impl Into<StopControl>,
        discordance_fraction: f64,
        edges: impl IntoIterator<Item = Dyad>,
    ) -> Result<Self, Error> {
        let coefs = model.coefs(formation, persistence)?;
        let proposal = DiscordTnt::new(discordance_fraction)?;
        let stop = AnyStop::new(control.into())?;
        let dn = DynNet::new(attrs.n_nodes() as u32, edges);
        let parts = StergmParts::new(&model, &coefs, &attrs);
        Ok(Self { model, parts, attrs, dn, proposal, stop, separable: false })
    }

    /// Steps separably ([`DynNet::step_separable`]: persistence drawn exactly,
    /// formation exactly or by MCMC over the non-edges of y0), or by tergm's
    /// single chain (the default).
    ///
    /// # Errors
    ///
    /// If `separable` and the model has no persistence model, or a
    /// dyad-dependent one.
    pub fn set_separable(&mut self, separable: bool) -> Result<(), Error> {
        if separable && !self.model.persistence.as_ref().is_some_and(crate::Model::is_dyad_independent) {
            return Err(Error::InvalidControl("a separable step needs a dyad-independent persistence model"));
        }
        self.separable = separable;
        Ok(())
    }

    /// New coefficients: the parts whose coefficients changed are recomputed
    /// (only the constant, if only `edges` moved).
    ///
    /// # Errors
    ///
    /// If their numbers differ from the models', one is NaN or +Inf, or which
    /// ones are -Inf changed (then nothing changes).
    pub fn set_coefs(&mut self, formation: &[f64], persistence: Option<&[f64]>) -> Result<(), Error> {
        let coefs = self.model.coefs(formation, persistence)?;
        let new = || std::iter::once(coefs.formation()).chain(coefs.persistence()).map(crate::Coefs::values);
        let zeros = |v: &[f64]| v.iter().map(|&x| x == f64::NEG_INFINITY).collect::<Vec<_>>();
        if self.parts.each_mut().zip(new()).any(|(p, c)| zeros(p.values()) != zeros(c)) {
            return Err(Error::InvalidControl(
                "compiled model: the structural zeros (-Inf coefficients) are fixed",
            ));
        }
        let models = std::iter::once(&self.model.formation).chain(self.model.persistence.as_ref());
        for ((p, m), c) in self.parts.each_mut().zip(models).zip(new()) {
            p.set_values(m, &self.attrs, c);
        }
        Ok(())
    }

    /// Updates the parts after the attributes changed at `nodes` (every node
    /// if `None`); only the parts that read `attr`, if given.
    fn refresh(&mut self, attr: Option<AttrId>, nodes: Option<&[u32]>) {
        let models = std::iter::once(&self.model.formation).chain(self.model.persistence.as_ref());
        for (p, m) in self.parts.each_mut().zip(models) {
            if attr.is_none_or(|id| p.reads(m, id)) {
                match nodes {
                    Some(nodes) => p.refresh(m, &self.attrs, nodes),
                    None => p.refresh_all(m, &self.attrs),
                }
            }
        }
    }

    /// Updates the parts after the population became the nodes `kept` (old
    /// ids, in order) and the arrivals after them.
    fn renumber(&mut self, kept: &[u32]) {
        let models = std::iter::once(&self.model.formation).chain(self.model.persistence.as_ref());
        for (p, m) in self.parts.each_mut().zip(models) {
            p.renumber(m, &self.attrs, kept);
        }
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
        self.refresh(Some(attr.id), Some(&changed));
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
        self.refresh(Some(attr.id), Some(nodes));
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
        self.refresh(None, None);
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
        let kept = kept_nodes(self.attrs.n_nodes(), ids)?;
        self.attrs = self.attrs.subset(&kept);
        self.renumber(&kept);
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
        let (codes, values) = split_columns(columns)?;
        let kept: Vec<u32> = (0..self.attrs.n_nodes() as u32).collect();
        self.attrs.push_nodes(n_new, &codes, &values)?;
        self.dn.add_nodes(n_new as u32);
        self.renumber(&kept);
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
        let kept = kept_nodes(self.attrs.n_nodes(), deleted)?;
        let (codes, values) = split_columns(added)?;
        let mut attrs = self.attrs.subset(&kept);
        attrs.push_nodes(n_added, &codes, &values)?;
        self.attrs = attrs;
        self.renumber(&kept);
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

    /// One time step: returns the number of MH proposals (of formation, for a
    /// separable step).
    ///
    /// # Panics
    ///
    /// Never: [`set_separable`](Self::set_separable) checks that the model can
    /// be stepped separably.
    pub fn step(&mut self, rng: &mut Rng) -> u32 {
        if self.separable {
            return self
                .dn
                .step_separable_parts(&self.model, &self.parts, &self.attrs, &mut self.stop, rng)
                .expect("checked by set_separable");
        }
        let mut scorer = PartsScorer::new(&self.model, &self.parts, &self.attrs);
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

    /// The models' parts.
    pub fn parts(&self) -> &StergmParts {
        &self.parts
    }

    /// The number of node types of the formation and persistence tables (0 for
    /// none).
    pub fn n_types(&self) -> (usize, usize) {
        (self.parts.formation().plan().n_types(), self.parts.persistence().map_or(0, |p| p.plan().n_types()))
    }
}
