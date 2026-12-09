//! A STERGM compiled for a simulation and kept from step to step: the crate's
//! one entry point.
//!
//! [`CompiledStergm::new`] builds the models of its specs on the nodes'
//! attributes, precomputes their linear predictors' parts, and keeps them up
//! to date as the coefficients, the attributes and the population change.
//!
//! What a compiled model fixes: its specs (terms, attributes and their levels)
//! and which coefficients are -Inf (structural zeros). Its population has at
//! least 2 nodes, from compilation to the last departure: with fewer there is
//! no dyad, and a change that would leave fewer is refused. What can change between
//! steps: the finite coefficients, the attributes' codes and values, the nodes
//! (deleted and added, or the whole population replaced), the network, and the
//! [`Control`].

use crate::calibration::{Calibration, CalibrationReport, Flows, Steps};
use crate::engine::dyadindep::DrawCache;
use crate::engine::{self, DiscordTnt, Stop, kept_nodes, thinning};
use crate::network::Network;
use crate::spec::{GivenColumns, attribute_table};
use rand::Rng;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::{
    Attributes, CategoricalId, Columns, Dyad, DynamicNetwork, Error, ModelSpec, StergmEtaParts,
    StergmModel, StopControl,
};

/// How a compiled STERGM steps.
///
/// With the `serde` feature it reads and writes as data, a field left out
/// taking its default: `{"sampler": "separable", "stop": {"per_node": 2.0}}`.
/// Reading does not check the settings:
/// [`CompiledStergm::new`](CompiledStergm::new) and
/// [`set_control`](CompiledStergm::set_control) do.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(default, deny_unknown_fields)
)]
pub struct Control {
    /// How many Metropolis-Hastings proposals a step makes: tergm's chain, and
    /// the formation chain of the separable step.
    pub stop: StopControl,
    /// discordTNT's share of proposals among the dyads toggled earlier in the
    /// step, in [0, 1): tergm's chain only. EpiModel uses 0 for duration-1
    /// networks.
    pub discordance_fraction: f64,
    /// tergm's chain, the separable step, or an exact draw.
    pub sampler: Sampler,
}

impl Default for Control {
    /// tergm's chain with tergm's defaults.
    fn default() -> Self {
        Self {
            stop: StopControl::default(),
            discordance_fraction: 0.5,
            sampler: Sampler::Chain,
        }
    }
}

/// How a time step is drawn.
///
/// More samplers may come: match with a wildcard arm. As data (the `serde`
/// feature): `"chain"`, `"separable"`, `{"exact": "thinning"}`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(rename_all = "snake_case")
)]
#[non_exhaustive]
pub enum Sampler {
    /// tergm's single chain over formation and persistence (discordTNT), or
    /// over the formation model alone on the current network without a
    /// persistence model (EpiModel's duration-1 networks). The sampler for
    /// parity with tergm, and for a dyad-dependent persistence model.
    #[default]
    Chain,
    /// Persistence drawn exactly (one Bernoulli per edge), formation exactly
    /// if every formation term is dyad-independent, otherwise by MCMC over the
    /// non-edges of the previous network. Needs a dyad-independent persistence
    /// model. The sampler for such models outside parity: the step's
    /// distribution, with at most as many proposals as tergm's chain, often
    /// half.
    Separable,
    /// A fresh exact draw from the formation model at every step, for a
    /// duration-1 network: no persistence model, and a dyad-independent
    /// formation model. The sampler for such networks: tergm's chain from the
    /// previous network keeps many of its edges.
    Exact(Draw),
}

/// How an exact draw from a dyad-independent model is made. Each gives every
/// dyad its probability, independently.
///
/// More draws may come: match with a wildcard arm. As data (the `serde`
/// feature): `"thinning"`, `"types"`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(rename_all = "snake_case")
)]
#[non_exhaustive]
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

/// A model spec and its coefficients, in the spec's statistic order: the
/// formation or the persistence model of [`CompiledStergm::new`].
///
/// It borrows both: compiling copies what it keeps.
#[derive(Clone, Copy, Debug)]
pub struct ModelInput<'a> {
    /// The model's spec.
    pub spec: &'a ModelSpec,
    /// One coefficient per statistic of the spec ([`ModelSpec::n_stats`]):
    /// -Inf for a structural zero.
    pub coefs: &'a [f64],
}

impl<'a> ModelInput<'a> {
    /// The spec `spec` with the coefficients `coefs`.
    #[must_use]
    pub fn new(spec: &'a ModelSpec, coefs: &'a [f64]) -> Self {
        Self { spec, coefs }
    }
}

/// A STERGM compiled for a simulation: its specs and models, their parts, the
/// attributes, the network and the step's controls, kept from step to step.
///
/// A clone is an independent copy of the whole state: replicates fork from
/// one compiled model, each stepped with its own generator.
#[derive(Clone, Debug)]
pub struct CompiledStergm {
    formation: ModelSpec,
    persistence: Option<ModelSpec>,
    model: StergmModel,
    parts: StergmEtaParts,
    attributes: Attributes,
    dynamic_network: DynamicNetwork,
    control: Control,
    proposal: DiscordTnt,
    stop: Stop,
    cache: DrawCache,
}

impl CompiledStergm {
    /// Compiles a STERGM on the network of `edges` (distinct dyads) on
    /// `n_nodes` nodes:
    /// - `formation`: the formation model's spec and its coefficients;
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
        formation: ModelInput<'_>,
        persistence: Option<ModelInput<'_>>,
        n_nodes: u32,
        columns: Columns,
        edges: impl IntoIterator<Item = Dyad>,
        control: Control,
    ) -> Result<Self, Error> {
        if n_nodes < 2 {
            return Err(Error::TooFewNodes(n_nodes));
        }
        let specs: Vec<&ModelSpec> = std::iter::once(formation.spec)
            .chain(persistence.map(|p| p.spec))
            .collect();
        let attributes = attribute_table(&specs, n_nodes as usize, columns)?;
        let model = StergmModel {
            formation: formation.spec.build(&attributes)?,
            persistence: persistence.map(|p| p.spec.build(&attributes)).transpose()?,
        };
        let persistence_values = persistence
            .map(|p| p.spec.model_coefs(p.coefs))
            .transpose()?;
        let formation_values = formation.spec.model_coefs(formation.coefs)?;
        let coefs = model.coefs(&formation_values, persistence_values.as_deref())?;
        let dynamic_network = DynamicNetwork::of(Network::checked(n_nodes, edges)?);
        let parts = StergmEtaParts::new(&model, &coefs, &attributes);
        let (proposal, stop) = Self::check_control(&model, control)?;
        Ok(Self {
            formation: formation.spec.clone(),
            persistence: persistence.map(|p| p.spec.clone()),
            model,
            parts,
            attributes,
            dynamic_network,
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
        match control.sampler {
            Sampler::Chain => {}
            Sampler::Separable => engine::can_step_separably(model)?,
            Sampler::Exact(draw) => {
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
    /// proposals), or the sampler does not fit the model: the separable step
    /// needs a dyad-independent persistence model, an exact draw no persistence
    /// model and a dyad-independent formation model (categorical attributes
    /// only, by types). Then nothing changes.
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
        let persistence_values = match (&self.persistence, persistence) {
            (Some(spec), Some(values)) => Some(spec.model_coefs(values)?),
            (None, None) => None,
            _ => return Err(Error::PersistenceMismatch),
        };
        let coefs = self.model.coefs(
            &self.formation.model_coefs(formation)?,
            persistence_values.as_deref(),
        )?;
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
            p.set_coefs(m, &self.attributes, c);
        }
        Ok(())
    }

    /// Updates the parts that read the categorical column `id`, after
    /// it changed at `nodes`.
    fn refresh(&mut self, id: CategoricalId, nodes: &[u32]) {
        for (p, m) in self.parts.each_with(&self.model) {
            if p.reads(m, id) {
                p.refresh(m, &self.attributes, nodes);
            }
        }
    }

    /// Updates the parts after the population became the nodes `kept` (old
    /// ids, in order) and the arrivals after them.
    fn renumber(&mut self, kept: &[u32]) {
        for (p, m) in self.parts.each_with(&self.model) {
            p.renumber(m, &self.attributes, kept);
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
        let attribute = self.attributes.get_categorical(name)?;
        let old = self.attributes.codes(attribute.id).to_vec();
        self.attributes.set_codes(attribute, codes)?;
        let new = self.attributes.codes(attribute.id);
        let changed: Vec<u32> = (0..old.len())
            .filter(|&v| old[v] != new[v])
            .map(|v| v as u32)
            .collect();
        if !changed.is_empty() {
            self.refresh(attribute.id, &changed);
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
        let attribute = self.attributes.get_categorical(name)?;
        self.attributes.set_codes_at(attribute, nodes, codes)?;
        self.refresh(attribute.id, nodes);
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
        let attribute = self.attributes.get_numeric(name)?;
        if self.attributes.values(attribute.id) == values.as_slice() {
            return Ok(());
        }
        self.attributes.insert_numeric(name, values)?;
        // the nodal values only: a numeric attribute makes no node type
        for (p, m) in self.parts.each_with(&self.model) {
            p.refresh_nodal(m, &self.attributes);
        }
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
        let kept = kept_nodes(self.attributes.n_nodes(), ids)?;
        if kept.len() < 2 {
            return Err(Error::TooFewNodes(kept.len() as u32));
        }
        self.dynamic_network.keep_nodes(&kept);
        self.attributes = self.attributes.subset(&kept);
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
    /// code or value out of range, or the population would pass `u32::MAX`
    /// nodes ([`Error::TooManyNodes`]); then nothing changes.
    pub fn add_nodes(&mut self, n_new: u32, columns: Columns) -> Result<(), Error> {
        check_n_nodes(self.attributes.n_nodes(), n_new)?;
        let Arrivals { codes, values } = self.arrivals(columns, n_new)?;
        let kept: Vec<u32> = (0..self.attributes.n_nodes() as u32).collect();
        self.attributes
            .push_nodes(n_new as usize, &codes, &values)?;
        self.dynamic_network.add_nodes(n_new);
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
        let kept = kept_nodes(self.attributes.n_nodes(), deleted)?;
        check_n_nodes(kept.len(), n_new)?;
        let Arrivals { codes, values } = self.arrivals(columns, n_new)?;
        let mut attributes = self.attributes.subset(&kept);
        attributes.push_nodes(n_new as usize, &codes, &values)?;
        if attributes.n_nodes() < 2 {
            return Err(Error::TooFewNodes(attributes.n_nodes() as u32));
        }
        let network = Network::checked(attributes.n_nodes() as u32, edges)?;
        self.attributes = attributes;
        self.renumber(&kept);
        self.dynamic_network = DynamicNetwork::of(network);
        Ok(())
    }

    /// Replaces the population: `n_nodes` nodes with their attributes
    /// `columns` (every attribute of the specs, as in [`new`](Self::new)) and
    /// the network of `edges` (distinct dyads). Every node's parts are computed
    /// afresh, so nodes are not matched to the old ones and their order is
    /// free. The specs, coefficients and controls stay, and so do the hazards
    /// the draw by types keeps (they are keyed by attribute codes, not nodes).
    ///
    /// # Errors
    ///
    /// If there are fewer than 2 nodes; an attribute is missing, unknown, of
    /// the wrong kind or length, or has a code out of range or a value that is
    /// not finite; or an edge is outside the network or given twice. Then
    /// nothing changes.
    pub fn replace_population(
        &mut self,
        n_nodes: u32,
        columns: Columns,
        edges: impl IntoIterator<Item = Dyad>,
    ) -> Result<(), Error> {
        if n_nodes < 2 {
            return Err(Error::TooFewNodes(n_nodes));
        }
        let specs: Vec<&ModelSpec> = std::iter::once(&self.formation)
            .chain(self.persistence.as_ref())
            .collect();
        let attributes = attribute_table(&specs, n_nodes as usize, columns)?;
        let network = Network::checked(n_nodes, edges)?;
        self.attributes = attributes;
        for (p, m) in self.parts.each_with(&self.model) {
            p.refresh_all_nodes(m, &self.attributes);
        }
        self.dynamic_network = DynamicNetwork::of(network);
        Ok(())
    }

    /// The columns of `n_new` arrivals in the table's order: the categorical
    /// ones (codes), then the numeric ones (values). Without arrivals, the
    /// columns may be left out.
    fn arrivals(&self, columns: Columns, n_new: u32) -> Result<Arrivals, Error> {
        let (categorical, numeric) = (
            self.attributes.categorical_names(),
            self.attributes.numeric_names(),
        );
        let mut given = GivenColumns::new(columns, |name| {
            categorical.contains(&name) || numeric.contains(&name)
        })?;
        let optional = n_new == 0;
        Ok(Arrivals {
            codes: categorical
                .iter()
                .map(|name| given.codes(name, optional))
                .collect::<Result<_, _>>()?,
            values: numeric
                .iter()
                .map(|name| given.values(name, optional))
                .collect::<Result<_, _>>()?,
        })
    }

    /// One time step: returns the number of MH proposals (of formation, for a
    /// separable step; 0 for an exact draw). `rng` is any [`rand::Rng`]: the
    /// caller picks the generator and seeds it.
    ///
    /// [`StopControl::PerNode`] makes at most `u32::MAX` proposals (its number
    /// saturates there). A separable step whose formation is a chain makes 0
    /// proposals from a complete network, which has no dyad left to form.
    ///
    /// # Errors
    ///
    /// tergm's chain ([`Sampler::Chain`]) never fails. The others can, on what
    /// [`set_control`](Self::set_control) cannot check because it depends on
    /// the coefficients and the nodes, which change after it; the error comes
    /// before any change, so the network is left as it was:
    /// - a draw by thinning (`Exact(Draw::Thinning)`, or a separable step's
    ///   formation drawn exactly) whose rate of candidates overflows, or is
    ///   far too large for the draw to end (a million per dyad), or whose node
    ///   weights are not valid: the coefficients, with the nodal values, are
    ///   too large ([`Error::Unsupported`]);
    /// - a draw by types (`Exact(Draw::Types)`) whose attributes' ranges of
    ///   codes multiply to more than 2^64 ([`Error::Unsupported`]): draw by
    ///   thinning instead.
    pub fn step(&mut self, rng: &mut (impl Rng + ?Sized)) -> Result<u32, Error> {
        match self.control.sampler {
            Sampler::Chain => Ok(self.dynamic_network.step_chain(
                &self.model,
                &self.parts,
                &self.attributes,
                &self.proposal,
                &mut self.stop,
                rng,
            )),
            Sampler::Separable => self.dynamic_network.step_separable(
                &self.model,
                &self.parts,
                &self.attributes,
                &mut self.stop,
                rng,
            ),
            Sampler::Exact(draw) => {
                self.dynamic_network.draw_exact(
                    &self.model.formation,
                    self.parts.formation(),
                    &self.attributes,
                    draw,
                    &mut self.cache,
                    rng,
                )?;
                Ok(0)
            }
        }
    }

    /// Calibrates the number of proposals per node of this model's steps, with
    /// its sampler: tergm's chain, or the separable step's formation chain (see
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
        rng: &mut (impl Rng + ?Sized),
    ) -> Result<CalibrationReport, Error> {
        calibration.validate()?;
        let separable = match self.control.sampler {
            Sampler::Chain => false,
            Sampler::Separable if !thinning::can_draw(&self.model.formation) => true,
            Sampler::Separable | Sampler::Exact(_) => {
                return Err(Error::Unsupported(
                    "calibration: the steps of this model make no proposals",
                ));
            }
        };
        let flows = Flows::of(&self.model, &self.formation, self.persistence.as_ref())?;
        let steps = Steps {
            model: &self.model,
            parts: &self.parts,
            attributes: &self.attributes,
            dynamic_network: &self.dynamic_network,
            proposal: &self.proposal,
            separable,
        };
        calibration.run(&steps, flows, rng)
    }

    /// The network.
    pub fn network(&self) -> &Network {
        self.dynamic_network.network()
    }

    /// The number of nodes.
    pub fn n_nodes(&self) -> u32 {
        self.attributes.n_nodes() as u32
    }

    /// The formation model's spec.
    pub fn formation(&self) -> &ModelSpec {
        &self.formation
    }

    /// The persistence model's spec, if any.
    pub fn persistence(&self) -> Option<&ModelSpec> {
        self.persistence.as_ref()
    }

    /// The parts of the linear predictors.
    #[cfg(test)]
    pub(crate) fn parts(&self) -> &StergmEtaParts {
        &self.parts
    }

    /// The hazards the draw by types keeps.
    #[cfg(test)]
    pub(crate) fn draw_cache(&self) -> &DrawCache {
        &self.cache
    }

    /// The number of node types of the formation and persistence tables (0 for
    /// none).
    pub fn n_types(&self) -> (usize, usize) {
        (
            self.parts.formation().decomposition().n_types(),
            self.parts
                .persistence()
                .map_or(0, |p| p.decomposition().n_types()),
        )
    }
}

/// The attributes of arriving nodes, one column per attribute of the table,
/// in its order.
struct Arrivals {
    /// The codes of each categorical attribute.
    codes: Vec<Vec<u32>>,
    /// The values of each numeric attribute.
    values: Vec<Vec<f64>>,
}

/// Checks that `n_nodes` nodes and `n_new` arrivals are a population a `u32`
/// counts.
fn check_n_nodes(n_nodes: usize, n_new: u32) -> Result<(), Error> {
    let total = n_nodes as u64 + u64::from(n_new);
    if total > u64::from(u32::MAX) {
        return Err(Error::TooManyNodes(total));
    }
    Ok(())
}
