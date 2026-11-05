//! A STERGM compiled for a simulation and kept from step to step: the crate's
//! one entry point.
//!
//! [`CompiledStergm::new`] builds the models of its specs on the nodes'
//! attributes, precomputes their linear predictors' parts, and keeps them up
//! to date as the coefficients, the attributes and the population change.
//!
//! What a compiled model fixes: its specs (terms, attributes and their levels)
//! and which coefficients are -Inf (structural zeros). What can change between
//! steps: the finite coefficients, the attributes' codes and values, the nodes
//! (deleted and added), the network, and the [`Control`].

use crate::calibration::{Calibration, CalibrationReport, Moments, add_flows};
use crate::engine::dyadindep::DrawCache;
use crate::engine::{self, DiscordTnt, Stop, kept_nodes, thinning};
use crate::network::Network;
use crate::spec::attribute_table;
use crate::{
    AttrColumn, Attributes, CatId, Columns, Dyad, DynNet, Error, ModelSpec, Rng, StergmModel,
    StergmParts, StopControl,
};

/// How a compiled STERGM steps.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Control {
    /// How many Metropolis-Hastings proposals a step makes: tergm's chain, and
    /// the formation chain of the separable step.
    pub stop: StopControl,
    /// discordTNT's share of proposals among the dyads toggled earlier in the
    /// step, in [0, 1): tergm's chain only. EpiModel uses 0 for duration-1
    /// networks.
    pub discordance_fraction: f64,
    /// tergm's chain, the separable step, or an exact draw.
    pub mode: Mode,
}

impl Default for Control {
    /// tergm's chain with tergm's defaults.
    fn default() -> Self {
        Self {
            stop: StopControl::default(),
            discordance_fraction: 0.5,
            mode: Mode::Chain,
        }
    }
}

/// How a time step is drawn.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Mode {
    /// tergm's single chain over formation and persistence (discordTNT), or
    /// over the formation model alone on the current network without a
    /// persistence model (EpiModel's duration-1 networks). The mode for parity
    /// with tergm, and for a dyad-dependent persistence model.
    #[default]
    Chain,
    /// Persistence drawn exactly (one Bernoulli per edge), formation exactly
    /// if every formation term is dyad-independent, otherwise by MCMC over the
    /// non-edges of the previous network. Needs a dyad-independent persistence
    /// model. The mode for such models outside parity: the step's
    /// distribution, with at most as many proposals as tergm's chain, often
    /// half.
    Separable,
    /// A fresh exact draw from the formation model at every step, for a
    /// duration-1 network: no persistence model, and a dyad-independent
    /// formation model. The mode for such networks: tergm's chain from the
    /// previous network keeps many of its edges.
    Exact(Draw),
}

/// How an exact draw from a dyad-independent model is made. Both give every
/// dyad its probability, independently.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Draw {
    /// By Poisson thinning over node pairs: any attributes, no kept state.
    #[default]
    Thinning,
    /// By node types (each pair of types a binomial number of edges, by
    /// geometric skips), with hazards kept between draws: categorical
    /// attributes only. Faster than thinning when they make few node types;
    /// its cost grows with the square of their number.
    Types,
}

/// A STERGM compiled for a simulation: its specs and models, their parts, the
/// attributes, the network and the step's controls, kept from step to step.
#[derive(Debug)]
pub struct CompiledStergm {
    formation: ModelSpec,
    persistence: Option<ModelSpec>,
    model: StergmModel,
    parts: StergmParts,
    attrs: Attributes,
    dn: DynNet,
    control: Control,
    proposal: DiscordTnt,
    stop: Stop,
    cache: DrawCache,
}

impl CompiledStergm {
    /// Compiles a STERGM on the network of `edges` (distinct dyads) on
    /// `n_nodes` nodes:
    /// - `formation`: the formation model's spec and its coefficients, one per
    ///   statistic of the spec ([`ModelSpec::n_stats`]; -Inf for a structural
    ///   zero);
    /// - `persistence`: the same for the persistence model, or `None` for a
    ///   duration-1 network (the formation model alone);
    /// - `columns`: the nodes' attributes by name, every attribute of the
    ///   specs, codes into the spec's levels or numeric values;
    /// - `control`: how it steps.
    ///
    /// # Errors
    ///
    /// If there are fewer than 2 nodes; a spec is invalid or the two differ on
    /// an attribute; a coefficient vector has the wrong length or a NaN or
    /// +Inf; an attribute is missing, unknown, of the wrong kind or length, or
    /// has a code out of range; an edge is outside the network or given twice;
    /// or `control` is invalid or does not fit the model (see
    /// [`set_control`](Self::set_control)).
    pub fn new(
        formation: (&ModelSpec, &[f64]),
        persistence: Option<(&ModelSpec, &[f64])>,
        n_nodes: u32,
        columns: Columns,
        edges: impl IntoIterator<Item = Dyad>,
        control: Control,
    ) -> Result<Self, Error> {
        if n_nodes < 2 {
            return Err(Error::TooFewNodes(n_nodes));
        }
        let (form_spec, form_values) = formation;
        let specs: Vec<&ModelSpec> = std::iter::once(form_spec)
            .chain(persistence.map(|p| p.0))
            .collect();
        let attrs = attribute_table(&specs, n_nodes as usize, columns)?;
        let model = StergmModel {
            formation: form_spec.build(&attrs)?,
            persistence: persistence
                .map(|(spec, _)| spec.build(&attrs))
                .transpose()?,
        };
        let pers_values = persistence
            .map(|(spec, values)| spec.model_coefs(values))
            .transpose()?;
        let coefs = model.coefs(&form_spec.model_coefs(form_values)?, pers_values.as_deref())?;
        let dn = DynNet::of(Network::checked(n_nodes, edges)?);
        let parts = StergmParts::new(&model, &coefs, &attrs);
        let (proposal, stop) = Self::check_control(&model, control)?;
        Ok(Self {
            formation: form_spec.clone(),
            persistence: persistence.map(|p| p.0.clone()),
            model,
            parts,
            attrs,
            dn,
            control,
            proposal,
            stop,
            cache: DrawCache::default(),
        })
    }

    /// The proposal and stopping rule of `control`, if it fits `model`.
    fn check_control(model: &StergmModel, control: Control) -> Result<(DiscordTnt, Stop), Error> {
        let proposal = DiscordTnt::new(control.discordance_fraction)?;
        let stop = Stop::new(control.stop)?;
        match control.mode {
            Mode::Chain => {}
            Mode::Separable => engine::can_step_separably(model)?,
            Mode::Exact(draw) => {
                if model.persistence.is_some() {
                    return Err(Error::Unsupported(
                        "an exact draw replaces the network at every step: no persistence model",
                    ));
                }
                engine::can_draw(&model.formation, draw)?;
            }
        }
        Ok((proposal, stop))
    }

    /// New controls.
    ///
    /// # Errors
    ///
    /// If a setting is out of range (`discordance_fraction` outside [0, 1),
    /// tergm's controls, proposals per node not finite and positive, 0 fixed
    /// proposals), or the mode does not fit the model: the separable step needs
    /// a dyad-independent persistence model, an exact draw no persistence model
    /// and a dyad-independent formation model (categorical attributes only, by
    /// types). Then nothing changes.
    pub fn set_control(&mut self, control: Control) -> Result<(), Error> {
        let (proposal, stop) = Self::check_control(&self.model, control)?;
        self.control = control;
        self.proposal = proposal;
        self.stop = stop;
        Ok(())
    }

    /// The controls.
    pub fn control(&self) -> Control {
        self.control
    }

    /// New coefficients, one per statistic of each spec: the parts whose
    /// coefficients changed are recomputed (only the constant, if only `edges`
    /// moved).
    ///
    /// # Errors
    ///
    /// If their numbers differ from the specs', one is NaN or +Inf, or which
    /// ones are -Inf changed (then nothing changes).
    pub fn set_coefs(
        &mut self,
        formation: &[f64],
        persistence: Option<&[f64]>,
    ) -> Result<(), Error> {
        let pers = match (&self.persistence, persistence) {
            (Some(spec), Some(values)) => Some(spec.model_coefs(values)?),
            (None, None) => None,
            _ => return Err(Error::PersistenceMismatch),
        };
        let coefs = self
            .model
            .coefs(&self.formation.model_coefs(formation)?, pers.as_deref())?;
        let zeros = |c: &crate::Coefs| {
            c.values()
                .iter()
                .map(|&x| x == f64::NEG_INFINITY)
                .collect::<Vec<_>>()
        };
        let parts = std::iter::once(self.parts.formation()).chain(self.parts.persistence());
        if parts
            .zip(coefs.each())
            .any(|(p, c)| zeros(p.coefs()) != zeros(c))
        {
            return Err(Error::Unsupported(
                "compiled model: the structural zeros (-Inf coefficients) are fixed",
            ));
        }
        for ((p, m), c) in self.parts.each_with(&self.model).zip(coefs.each()) {
            p.set_coefs(m, &self.attrs, c);
        }
        Ok(())
    }

    /// Updates the parts after the attributes changed at `nodes` (every node
    /// if `None`); only the parts that read `attr`, if given.
    fn refresh(&mut self, attr: Option<CatId>, nodes: Option<&[u32]>) {
        for (p, m) in self.parts.each_with(&self.model) {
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
        for (p, m) in self.parts.each_with(&self.model) {
            p.renumber(m, &self.attrs, kept);
        }
    }

    /// New codes for the categorical attribute `name` (every node); only the
    /// nodes whose code changed are updated.
    ///
    /// # Errors
    ///
    /// If the model reads no categorical attribute `name`, or the codes do not
    /// cover the nodes or are out of range (then nothing changes).
    pub fn set_codes(&mut self, name: &str, codes: Vec<u32>) -> Result<(), Error> {
        let attr = self.attrs.get_categorical(name)?;
        let old = self.attrs.codes(attr.id).to_vec();
        self.attrs.set_codes(attr, codes)?;
        let new = self.attrs.codes(attr.id);
        let changed: Vec<u32> = (0..old.len())
            .filter(|&v| old[v] != new[v])
            .map(|v| v as u32)
            .collect();
        if !changed.is_empty() {
            self.refresh(Some(attr.id), Some(&changed));
        }
        Ok(())
    }

    /// New codes for some nodes (`nodes`, `codes`) of the categorical attribute
    /// `name`: the update of [`set_codes`](Self::set_codes) without passing every
    /// node.
    ///
    /// # Errors
    ///
    /// If the model reads no categorical attribute `name`, `nodes` and `codes`
    /// differ in length, a node is outside the population or a code out of
    /// range (then nothing changes).
    pub fn update_codes(&mut self, name: &str, nodes: &[u32], codes: &[u32]) -> Result<(), Error> {
        let attr = self.attrs.get_categorical(name)?;
        self.attrs.set_codes_at(attr, nodes, codes)?;
        self.refresh(Some(attr.id), Some(nodes));
        Ok(())
    }

    /// New values for the numeric attribute `name` (every node); nothing to
    /// update if they are the same.
    ///
    /// # Errors
    ///
    /// If the model reads no numeric attribute `name`, or the values do not
    /// cover the nodes or are not finite (then nothing changes).
    pub fn set_values(&mut self, name: &str, values: Vec<f64>) -> Result<(), Error> {
        let attr = self.attrs.get_numeric(name)?;
        if self.attrs.values(attr.id) == values.as_slice() {
            return Ok(());
        }
        self.attrs.insert_numeric(name, values)?;
        self.refresh(None, None);
        Ok(())
    }

    /// Deletes nodes, their edges with them; the other ids shift down to stay
    /// contiguous (node k becomes k - #{deleted ids < k}), like EpiModel's
    /// `delete_vertices()`.
    ///
    /// # Errors
    ///
    /// If an id is outside the population or repeated, or fewer than 2 nodes
    /// would remain (then nothing changes).
    pub fn delete_nodes(&mut self, ids: &[u32]) -> Result<(), Error> {
        let kept = kept_nodes(self.attrs.n_nodes(), ids)?;
        if kept.len() < 2 {
            return Err(Error::TooFewNodes(kept.len() as u32));
        }
        self.dn.keep_nodes(&kept);
        self.attrs = self.attrs.subset(&kept);
        self.renumber(&kept);
        Ok(())
    }

    /// Adds `n_new` nodes without edges, ids after the current ones, with their
    /// attributes `columns` by name (every attribute of the specs; none if
    /// `n_new` is 0).
    ///
    /// # Errors
    ///
    /// If a column is missing, unknown, of the wrong kind or length, or has a
    /// code or value out of range (then nothing changes).
    pub fn add_nodes(&mut self, n_new: u32, columns: Columns) -> Result<(), Error> {
        let (codes, values) = self.arrivals(columns, n_new)?;
        let kept: Vec<u32> = (0..self.attrs.n_nodes() as u32).collect();
        self.attrs.push_nodes(n_new as usize, &codes, &values)?;
        self.dn.add_nodes(n_new);
        self.renumber(&kept);
        Ok(())
    }

    /// Departures (`deleted`, as [`delete_nodes`](Self::delete_nodes)), then
    /// `n_new` arrivals (`columns`, as [`add_nodes`](Self::add_nodes)), then the
    /// network of `edges` (distinct dyads, on the new population): one rebuild
    /// of the network, where the three calls make two.
    ///
    /// # Errors
    ///
    /// As [`delete_nodes`](Self::delete_nodes) and
    /// [`add_nodes`](Self::add_nodes), fewer than 2 nodes in the new
    /// population, or an edge outside it or given twice (then nothing
    /// changes).
    pub fn rebuild(
        &mut self,
        deleted: &[u32],
        n_new: u32,
        columns: Columns,
        edges: impl IntoIterator<Item = Dyad>,
    ) -> Result<(), Error> {
        let kept = kept_nodes(self.attrs.n_nodes(), deleted)?;
        let (codes, values) = self.arrivals(columns, n_new)?;
        let mut attrs = self.attrs.subset(&kept);
        attrs.push_nodes(n_new as usize, &codes, &values)?;
        if attrs.n_nodes() < 2 {
            return Err(Error::TooFewNodes(attrs.n_nodes() as u32));
        }
        let network = Network::checked(attrs.n_nodes() as u32, edges)?;
        self.attrs = attrs;
        self.renumber(&kept);
        self.dn = DynNet::of(network);
        Ok(())
    }

    /// The columns of `n_new` arrivals in the table's order: the categorical
    /// ones (codes), then the numeric ones (values). Without arrivals, the
    /// columns may be left out.
    #[allow(clippy::type_complexity)]
    fn arrivals(
        &self,
        columns: Columns,
        n_new: u32,
    ) -> Result<(Vec<Vec<u32>>, Vec<Vec<f64>>), Error> {
        let mut given: std::collections::HashMap<String, AttrColumn> =
            std::collections::HashMap::new();
        for (name, column) in columns {
            let known = self.attrs.categorical_names().contains(&name.as_str())
                || self.attrs.numeric_names().contains(&name.as_str());
            if !known {
                return Err(Error::UnknownAttribute(name));
            }
            if given.insert(name.clone(), column).is_some() {
                return Err(Error::InvalidSpec(format!(
                    "attribute `{name}` given twice"
                )));
            }
        }
        let mut take = |name: &str, empty: AttrColumn| match given.remove(name) {
            Some(column) => Ok(column),
            None if n_new == 0 => Ok(empty),
            None => Err(Error::MissingAttribute(name.to_owned())),
        };
        let wrong_kind = |name: &str, kind: &str| {
            Error::InvalidSpec(format!("attribute `{name}`: expected {kind}"))
        };
        let mut codes = Vec::new();
        for name in self.attrs.categorical_names() {
            match take(name, AttrColumn::Codes(Vec::new()))? {
                AttrColumn::Codes(c) => codes.push(c),
                AttrColumn::Values(_) => return Err(wrong_kind(name, "codes")),
            }
        }
        let mut values = Vec::new();
        for name in self.attrs.numeric_names() {
            match take(name, AttrColumn::Values(Vec::new()))? {
                AttrColumn::Values(v) => values.push(v),
                AttrColumn::Codes(_) => return Err(wrong_kind(name, "values")),
            }
        }
        Ok((codes, values))
    }

    /// One time step: returns the number of MH proposals (of formation, for a
    /// separable step; 0 for an exact draw).
    ///
    /// # Panics
    ///
    /// Never: [`set_control`](Self::set_control) checks that the model can be
    /// stepped this way.
    pub fn step(&mut self, rng: &mut Rng) -> u32 {
        match self.control.mode {
            Mode::Chain => self.dn.step_chain(
                &self.model,
                &self.parts,
                &self.attrs,
                &self.proposal,
                &mut self.stop,
                rng,
            ),
            Mode::Separable => {
                self.dn
                    .step_separable(&self.model, &self.parts, &self.attrs, &mut self.stop, rng)
            }
            Mode::Exact(draw) => {
                self.dn
                    .draw_exact(
                        &self.model.formation,
                        self.parts.formation(),
                        &self.attrs,
                        draw,
                        &mut self.cache,
                        rng,
                    )
                    .expect("checked by set_control");
                0
            }
        }
    }

    /// Calibrates the number of proposals per node of this model's steps, in
    /// its mode: tergm's chain, or the separable step's formation chain (see
    /// [`Calibration`] and the module `calibration`). Every step starts from
    /// the current state, which does not change: the model should be at
    /// equilibrium, on the network of its fit for instance. Each of the
    /// `replicates` steps runs the reference's number of proposals, and each
    /// candidate is read on the way, after its own number: about `replicates *
    /// reference` proposals per node.
    ///
    /// # Errors
    ///
    /// If a setting is out of range, or the steps make no proposals (an exact
    /// draw, or a separable step whose formation model is drawn exactly).
    pub fn calibrate(
        &self,
        calibration: &Calibration,
        rng: &mut Rng,
    ) -> Result<CalibrationReport, Error> {
        calibration.check()?;
        let separable = match self.control.mode {
            Mode::Chain => false,
            Mode::Separable if !thinning::can_draw(&self.model.formation) => true,
            Mode::Separable | Mode::Exact(_) => {
                return Err(Error::Unsupported(
                    "calibration: the steps of this model make no proposals",
                ));
            }
        };
        let dissolution = self.persistence.as_ref().unwrap_or(&self.formation);
        let form_names = self.formation.names()?;
        let diss_names = dissolution.names()?;
        let (n_form, n_diss) = (form_names.len(), diss_names.len());
        let names: Vec<String> = form_names
            .into_iter()
            .map(|s| format!("formation: {s}"))
            .chain(diss_names.into_iter().map(|s| format!("dissolution: {s}")))
            .collect();
        let diss_model = self
            .model
            .persistence
            .as_ref()
            .unwrap_or(&self.model.formation);
        let flows = (&self.model.formation, n_form);
        let dissolutions = (diss_model, n_diss);
        let y0 = self.dn.network();
        // the proposals of a step at c per node, as `StopControl::PerNode(c)`
        // makes them: a step with fewer proposals is the start of one with
        // more, the same random numbers in the same order
        let n_nodes = f64::from(self.n_nodes());
        let count = |per_node: f64| ((per_node * n_nodes).round() as u32).max(1);
        let checkpoints: Vec<u32> = calibration.ladder.iter().map(|&c| count(c)).collect();
        let mut stop = Stop::new(StopControl::Fixed(count(calibration.reference)))?;
        let len = n_form + n_diss;
        let mut reference = Moments::new(len);
        let mut candidates = vec![Moments::new(len); checkpoints.len()];
        let mut differences = vec![Moments::new(len); checkpoints.len()];
        let mut rows = vec![vec![0.0; len]; checkpoints.len()];
        let (mut last, mut diff) = (vec![0.0; len], vec![0.0; len]);
        for _ in 0..calibration.replicates {
            let mut dn = self.dn.clone();
            for r in &mut rows {
                r.fill(0.0);
            }
            let mut next = 0;
            let observe = |k: u32, dn: &DynNet| {
                // candidates can round to the same number of proposals
                while next < checkpoints.len() && checkpoints[next] == k {
                    add_flows(
                        flows,
                        dissolutions,
                        &self.attrs,
                        y0,
                        dn.network(),
                        &mut rows[next],
                    );
                    next += 1;
                }
            };
            if separable {
                dn.step_separable_observed(
                    &self.model,
                    &self.parts,
                    &self.attrs,
                    &mut stop,
                    rng,
                    observe,
                );
            } else {
                dn.step_chain_observed(
                    &self.model,
                    &self.parts,
                    &self.attrs,
                    &self.proposal,
                    &mut stop,
                    rng,
                    observe,
                );
            }
            last.fill(0.0);
            add_flows(
                flows,
                dissolutions,
                &self.attrs,
                y0,
                dn.network(),
                &mut last,
            );
            reference.add(&last);
            for ((row, c), d) in rows.iter_mut().zip(&mut candidates).zip(&mut differences) {
                if separable {
                    // persistence is drawn after the formation chain, and
                    // whatever its length: the same draw for every candidate
                    row[n_form..].copy_from_slice(&last[n_form..]);
                }
                c.add(row);
                for ((x, &a), &b) in diff.iter_mut().zip(row.iter()).zip(&last) {
                    *x = a - b;
                }
                d.add(&diff);
            }
        }
        Ok(calibration.report(names, &reference, &candidates, &differences))
    }

    /// The network.
    pub fn network(&self) -> &Network {
        self.dn.network()
    }

    /// The number of nodes.
    pub fn n_nodes(&self) -> u32 {
        self.attrs.n_nodes() as u32
    }

    /// The formation model's spec.
    pub fn formation(&self) -> &ModelSpec {
        &self.formation
    }

    /// The persistence model's spec, if any.
    pub fn persistence(&self) -> Option<&ModelSpec> {
        self.persistence.as_ref()
    }

    /// The number of node types of the formation and persistence tables (0 for
    /// none).
    pub fn n_types(&self) -> (usize, usize) {
        (
            self.parts.formation().plan().n_types(),
            self.parts.persistence().map_or(0, |p| p.plan().n_types()),
        )
    }
}
