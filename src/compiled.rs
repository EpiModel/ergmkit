//! A STERGM compiled for a simulation and kept from step to step: the crate's
//! one entry point.
//!
//! [`CompiledStergm::new`] builds the models of its specs on the nodes'
//! attributes and precomputes their linear predictors' parts.
//!
//! What a compiled model fixes: its specs (terms, attributes and their levels)
//! and which coefficients are -Inf (structural zeros). What can change between
//! steps: the finite coefficients, the [`Control`], and the population (the
//! nodes, their attributes and the network), which always has at least 2
//! nodes: with fewer there is no dyad.

use crate::calibration::{Calibration, CalibrationReport, Flows, Steps};
use crate::compile::model::{check_predictor_overflow, check_structural_zeros};
use crate::engine::dyadindep::DrawCache;
use crate::engine::{self, DiscordTnt, Stop, thinning};
use crate::network::Network;
use crate::spec::attribute_table;
use rand::Rng;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

use crate::{
    Attributes, Columns, Dyad, DynamicNetwork, Error, ModelSpec, StergmEtaParts, StergmModel,
    StopControl,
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
    /// Persistence drawn exactly given the previous network (one Bernoulli
    /// per edge), formation exactly if every formation term is
    /// dyad-independent, otherwise by a chain whose proposals touch only the
    /// non-edges of the previous network. Needs a dyad-independent persistence
    /// model. The sampler for such models outside parity: it targets the
    /// step's distribution and spends no proposals on persistence, so it can
    /// need fewer than tergm's chain. When formation uses a chain,
    /// [`CompiledStergm::calibrate`] estimates its number of proposals.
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
    /// attributes only, whose levels make at most 2048 combinations. Faster
    /// than thinning when they make few node types; its cost grows with the
    /// square of their number.
    Types,
}

/// A model spec and its coefficients, in the spec's statistic order (see the
/// module [`spec`](crate::spec)): the formation or the persistence model of
/// [`CompiledStergm::new`].
///
/// It borrows both: compiling copies what it keeps.
#[derive(Clone, Copy, Debug)]
pub struct ModelInput<'a> {
    /// The model's spec.
    pub spec: &'a ModelSpec,
    /// One coefficient per statistic of the spec ([`ModelSpec::n_stats`]): -Inf
    /// for a structural zero, unless an added edge can lower the statistic.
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
    /// +Inf, or a -Inf on a statistic that an added edge can lower; an
    /// attribute is missing, unknown, given twice, of the wrong kind or
    /// length, or has a code out of range or a value that is not finite; a
    /// linear predictor could overflow ([`Error::PredictorOverflow`]); an edge
    /// is outside the network, joins a node to itself or is given twice; or
    /// `control` is invalid or does not fit the model (see
    /// [`set_control`](Self::set_control)).
    pub fn new(
        formation: ModelInput<'_>,
        persistence: Option<ModelInput<'_>>,
        n_nodes: u32,
        columns: Columns,
        edges: impl IntoIterator<Item = Dyad>,
        control: Control,
    ) -> Result<Self, Error> {
        let (attributes, network) = population(
            formation.spec,
            persistence.map(|p| p.spec),
            n_nodes,
            columns,
            edges,
        )?;
        let model = StergmModel {
            formation: formation.spec.build(&attributes)?,
            persistence: persistence.map(|p| p.spec.build(&attributes)).transpose()?,
        };
        let persistence_values = persistence
            .map(|p| p.spec.model_coefs(p.coefs))
            .transpose()?;
        let formation_values = formation.spec.model_coefs(formation.coefs)?;
        let coefs = model.coefs(&formation_values, persistence_values.as_deref())?;
        for (side, side_coefs) in model.models().zip(coefs.each()) {
            check_structural_zeros(side, &attributes, side_coefs)?;
            check_predictor_overflow(side, &attributes, side_coefs)?;
        }
        let dynamic_network = DynamicNetwork::of(network);
        let parts = StergmEtaParts::new(&model, &coefs, &attributes);
        let (proposal, stop) = Self::check_control(&model, &attributes, control)?;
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

    /// The proposal and stopping rule of `control`, if it fits `model` (built
    /// on `attributes`).
    fn check_control(
        model: &StergmModel,
        attributes: &Attributes,
        control: Control,
    ) -> Result<(DiscordTnt, Stop), Error> {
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
                engine::can_draw(&model.formation, attributes, draw)?;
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
    /// model and a dyad-independent formation model (by types: categorical
    /// attributes only, whose levels make at most 2048 combinations). Then
    /// nothing changes.
    pub fn set_control(&mut self, control: Control) -> Result<(), Error> {
        let (proposal, stop) = Self::check_control(&self.model, &self.attributes, control)?;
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
    /// If their numbers differ from the specs', one is NaN or +Inf, which
    /// ones are -Inf changed, or a linear predictor could overflow
    /// ([`Error::PredictorOverflow`]). Then nothing changes.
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
        for (side, side_coefs) in self.model.models().zip(coefs.each()) {
            check_predictor_overflow(side, &self.attributes, side_coefs)?;
        }
        for ((p, m), c) in self.parts.each_with(&self.model).zip(coefs.each()) {
            p.set_coefs(m, &self.attributes, c);
        }
        Ok(())
    }

    /// The population now: `n_nodes` nodes, node k being row k of each column
    /// of `columns` (every attribute of the specs, as in [`new`](Self::new)),
    /// and the network of `edges` (distinct dyads) on them. Each node's parts
    /// are computed from its attributes. The specs, coefficients and controls
    /// stay, and so do the hazards the draw by types keeps, which are keyed by
    /// the attributes' levels.
    ///
    /// # Errors
    ///
    /// If there are fewer than 2 nodes; an attribute is missing, unknown,
    /// given twice, of the wrong kind or length, or has a code out of range or
    /// a value that is not finite; an edge is outside the network, joins a
    /// node to itself or is given twice; or the new values let an added edge
    /// lower a statistic with a -Inf coefficient
    /// ([`Error::StructuralZero`]) or a linear predictor overflow
    /// ([`Error::PredictorOverflow`]). Then nothing changes.
    pub fn replace_population(
        &mut self,
        n_nodes: u32,
        columns: Columns,
        edges: impl IntoIterator<Item = Dyad>,
    ) -> Result<(), Error> {
        let (attributes, network) = population(
            &self.formation,
            self.persistence.as_ref(),
            n_nodes,
            columns,
            edges,
        )?;
        let parts = std::iter::once(self.parts.formation()).chain(self.parts.persistence());
        for (side, side_parts) in self.model.models().zip(parts) {
            check_structural_zeros(side, &attributes, side_parts.coefs())?;
            check_predictor_overflow(side, &attributes, side_parts.coefs())?;
        }
        self.attributes = attributes;
        for (p, m) in self.parts.each_with(&self.model) {
            p.compute_nodes(m, &self.attributes);
        }
        self.dynamic_network = DynamicNetwork::of(network);
        Ok(())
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
    /// tergm's chain ([`Sampler::Chain`]) and the draw by types
    /// (`Exact(Draw::Types)`) never fail. A draw by thinning
    /// (`Exact(Draw::Thinning)`, or a separable step's formation drawn
    /// exactly) can, on what [`set_control`](Self::set_control) cannot check
    /// because it depends on the coefficients and the nodes, which change
    /// after it: its rate of candidates overflows, or is far too large for the
    /// draw to end (a million per dyad), or a finite nodal value gives a scaled
    /// weight below the smallest positive normal number (values too far apart):
    /// [`Error::Unsupported`]. The error comes before any change, so the
    /// network is left as it was.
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
        calibration.run(&steps, &flows, rng)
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

/// The attribute table and the network of a population of `n_nodes` nodes,
/// for the models of `formation` and `persistence`.
///
/// # Errors
///
/// As [`CompiledStergm::replace_population`].
fn population(
    formation: &ModelSpec,
    persistence: Option<&ModelSpec>,
    n_nodes: u32,
    columns: Columns,
    edges: impl IntoIterator<Item = Dyad>,
) -> Result<(Attributes, Network), Error> {
    if n_nodes < 2 {
        return Err(Error::TooFewNodes(n_nodes));
    }
    let specs: Vec<&ModelSpec> = std::iter::once(formation).chain(persistence).collect();
    let attributes = attribute_table(&specs, n_nodes as usize, columns)?;
    Ok((attributes, Network::checked(n_nodes, edges)?))
}
