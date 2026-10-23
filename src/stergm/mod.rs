//! Separable temporal ERGMs, one time step at a time.
//!
//! tergm's `~ Form(formation) + Persist(persistence)` with its within-step
//! MCMC (`MCMCDyn1Step`): a [`Proposal`] (tergm's `discordTNT`) and a
//! [`StopRule`] (tergm's adaptive rule, or [`PerNode`]). Without a persistence
//! model, the formation model alone on the current network: EpiModel's
//! duration-1 networks. [`DynNet::step_separable`] draws the two parts
//! separately instead: persistence exactly, formation exactly or by MCMC over
//! the non-edges of y0.
//!
//! With y0 the network at the start of the step and y the current one, a
//! [`DynNet`] keeps:
//! - y, with its degrees;
//! - the discord set y xor y0 (the dyads toggled an odd number of times);
//! - the degrees of y | y0, where formation statistics are evaluated, and of
//!   y & y0, where persistence statistics are.
//!
//! Between steps, the discord set is empty and the three networks have the
//! same degrees.

mod proposal;
mod stop;
mod weighted;

use proposal::FormationTnt;
pub use proposal::{DiscordTnt, Proposal, Toggle};
pub use stop::{AnyStop, FixedSteps, PerNode, StopControl, StopRule, TergmControl, TergmStop};
pub use weighted::WeightedTnt;

use crate::dyadindep::{DrawCache, draw_dyadindep_cached};
use crate::math::logistic;
use crate::network::{DegreeNetwork, Network};
use crate::parts::{PartsScorer, StergmParts};
use crate::term::{Context, Term};
use crate::{Attributes, Coefs, Dyad, Error, Model, Rng};

/// A STERGM: a formation model and, unless the network has duration 1, a
/// persistence model.
#[derive(Debug)]
pub struct StergmModel {
    /// Statistics of y | y0 (or of y, without persistence).
    pub formation: Model,
    /// Statistics of y & y0.
    pub persistence: Option<Model>,
}

/// The coefficients of a [`StergmModel`].
#[derive(Clone, Debug)]
pub struct StergmCoefs {
    formation: Coefs,
    persistence: Option<Coefs>,
}

impl StergmModel {
    /// Checked coefficients: `persistence` exactly when the model has one.
    ///
    /// # Errors
    ///
    /// If persistence coefficients are given without a persistence model or
    /// the reverse, or as [`Coefs::new`].
    pub fn coefs(&self, formation: &[f64], persistence: Option<&[f64]>) -> Result<StergmCoefs, Error> {
        let persistence = match (&self.persistence, persistence) {
            (Some(model), Some(values)) => Some(Coefs::new(model, values)?),
            (None, None) => None,
            _ => return Err(Error::PersistenceMismatch),
        };
        Ok(StergmCoefs { formation: Coefs::new(&self.formation, formation)?, persistence })
    }
}

impl StergmModel {
    /// The formation model, then the persistence model if any.
    pub fn models(&self) -> impl Iterator<Item = &Model> {
        std::iter::once(&self.formation).chain(self.persistence.as_ref())
    }
}

impl StergmCoefs {
    /// The formation model's coefficients.
    pub fn formation(&self) -> &Coefs {
        &self.formation
    }

    /// The persistence model's coefficients, if any.
    pub fn persistence(&self) -> Option<&Coefs> {
        self.persistence.as_ref()
    }

    /// The formation coefficients, then the persistence ones if any.
    pub fn each(&self) -> impl Iterator<Item = &Coefs> {
        std::iter::once(&self.formation).chain(self.persistence.as_ref())
    }
}

/// A network evolving in discrete time (see the module documentation).
#[derive(Clone, Debug)]
pub struct DynNet {
    y: Network,
    discord: Network,
    form: DegreeNetwork,
    pers: DegreeNetwork,
    // exact draws' hazards, kept across draws and population changes
    draw_cache: DrawCache,
}

impl DynNet {
    /// A network on `n_nodes` nodes with `edges` (distinct dyads), added in
    /// order.
    pub fn new(n_nodes: u32, edges: impl IntoIterator<Item = Dyad>) -> Self {
        let mut y = Network::from_edges(n_nodes, edges);
        y.track_degrees();
        let form = DegreeNetwork::of(&y);
        let pers = DegreeNetwork::of(&y);
        Self { y, discord: Network::new(n_nodes), form, pers, draw_cache: DrawCache::default() }
    }

    /// The degrees of y | y0, where formation statistics are evaluated.
    pub fn formation_degrees(&self) -> &[u32] {
        self.form.degrees()
    }

    /// The degrees of y & y0, where persistence statistics are evaluated.
    pub fn persistence_degrees(&self) -> &[u32] {
        self.pers.degrees()
    }

    /// The current network.
    pub fn network(&self) -> &Network {
        &self.y
    }

    /// Number of nodes.
    pub fn n_nodes(&self) -> u32 {
        self.y.n_nodes()
    }

    /// Deletes nodes between time steps: their edges go, and the remaining
    /// ids shift down to stay contiguous (node k becomes k - #{deleted ids <
    /// k}), like EpiModel's `tergmLite` `delete_vertices()`.
    ///
    /// # Errors
    ///
    /// If an id is outside the network or repeated (then nothing changes).
    pub fn delete_nodes(&mut self, ids: &[u32]) -> Result<(), Error> {
        let kept = kept_nodes(self.n_nodes() as usize, ids)?;
        self.keep_nodes(&kept);
        Ok(())
    }

    /// Keeps the nodes `kept` (old ids, in order, from [`kept_nodes`]), which
    /// become `0..kept.len()`, and their edges, in y's order.
    pub(crate) fn keep_nodes(&mut self, kept: &[u32]) {
        const GONE: u32 = u32::MAX;
        let mut new_id = vec![GONE; self.n_nodes() as usize];
        for (k, &v) in kept.iter().enumerate() {
            new_id[v as usize] = k as u32;
        }
        let edges: Vec<Dyad> = self
            .y
            .edges()
            .iter()
            .filter_map(|d| {
                let (i, j) = (new_id[d.low() as usize], new_id[d.high() as usize]);
                (i != GONE && j != GONE).then(|| Dyad::new(i, j))
            })
            .collect();
        let draw_cache = std::mem::take(&mut self.draw_cache);
        *self = Self { draw_cache, ..Self::new(kept.len() as u32, edges) };
    }

    /// Adds `n_add` nodes without edges between time steps, ids
    /// `n_nodes..n_nodes + n_add`, like EpiModel's `add_vertices()`.
    pub fn add_nodes(&mut self, n_add: u32) {
        self.y.add_nodes(n_add);
        self.discord.add_nodes(n_add);
        self.form.add_nodes(n_add);
        self.pers.add_nodes(n_add);
    }

    /// Makes the edges `edges` (distinct dyads) between time steps, changing as
    /// few as possible: for a network kept between steps when something else
    /// edited its edgelist (EpiModel modules). The edges not in `edges` are
    /// removed first, scanning the edge array from the start (a removal moves
    /// the last edge into the gap, which is then examined), then the missing
    /// ones are added in the order of `edges`. Returns the numbers removed and
    /// added.
    pub fn sync_edges(&mut self, edges: &[Dyad]) -> (usize, usize) {
        let target = Network::from_edges(self.n_nodes(), edges.iter().copied());
        let mut removed = 0;
        let mut i = 0;
        while i < self.y.n_edges() {
            let dyad = self.y.edges()[i];
            if target.contains(dyad) {
                i += 1;
            } else {
                self.y.remove(dyad);
                removed += 1;
            }
        }
        let mut added = 0;
        for &dyad in target.edges() {
            if !self.y.contains(dyad) {
                self.y.insert(dyad);
                added += 1;
            }
        }
        self.reset_degrees();
        (removed, added)
    }

    /// After y was replaced between steps: y | y0 and y & y0 become y.
    fn reset_degrees(&mut self) {
        self.form.copy_from(&self.y);
        self.pers.copy_from(&self.y);
    }

    /// Removes every edge between time steps (the next step starts from the
    /// empty network).
    pub fn clear_edges(&mut self) {
        self.y.clear();
        self.form.clear();
        self.pers.clear();
    }

    /// Replaces the edges with an exact draw from a dyad-independent ERGM,
    /// in place of a time step (duration-1 networks), with the network's
    /// [`DrawCache`]. Returns the number of node types (see
    /// [`crate::draw_dyadindep`]).
    ///
    /// # Errors
    ///
    /// If `model` is not dyad-independent.
    pub fn draw_dyadindep(
        &mut self,
        model: &Model,
        coefs: &Coefs,
        attrs: &Attributes,
        rng: &mut Rng,
    ) -> Result<u32, Error> {
        let mut cache = std::mem::take(&mut self.draw_cache);
        let n_types = self.draw_dyadindep_with(model, coefs, attrs, rng, &mut cache);
        self.draw_cache = cache;
        n_types
    }

    /// The same draw with a [`DrawCache`] kept by the caller, so the cache can
    /// outlive the network: for a network rebuilt at every step, keep one
    /// cache per model. The draws are the same as with the network's own.
    ///
    /// # Errors
    ///
    /// If `model` is not dyad-independent.
    pub fn draw_dyadindep_with(
        &mut self,
        model: &Model,
        coefs: &Coefs,
        attrs: &Attributes,
        rng: &mut Rng,
        cache: &mut DrawCache,
    ) -> Result<u32, Error> {
        let n_types = draw_dyadindep_cached(&mut self.y, model, coefs, attrs, rng, cache)?;
        self.reset_degrees();
        Ok(n_types)
    }

    /// Replaces the edges with an exact draw from a dyad-independent ERGM by
    /// Poisson thinning ([`crate::draw_dyadindep_thinned`]), in place of a time
    /// step; unlike [`draw_dyadindep`](Self::draw_dyadindep), it handles numeric
    /// attributes and needs no cache. Returns the number of candidate pairs.
    ///
    /// # Errors
    ///
    /// If a term of `model` cannot be drawn this way (a dyad-dependent term).
    pub fn draw_dyadindep_thinned(
        &mut self,
        model: &Model,
        coefs: &Coefs,
        attrs: &Attributes,
        rng: &mut Rng,
    ) -> Result<u64, Error> {
        let candidates = crate::draw_dyadindep_thinned(&mut self.y, model, coefs, attrs, rng)?;
        self.reset_degrees();
        Ok(candidates)
    }

    /// One time step: returns the number of MH proposals. Builds the model's
    /// [`StergmParts`] for the call; to step several times with the same
    /// model, coefficients and attributes, build them once and use
    /// [`step_parts`](Self::step_parts), or keep a
    /// [`CompiledStergm`](crate::CompiledStergm).
    pub fn step(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attrs: &Attributes,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> u32 {
        let parts = StergmParts::new(model, coefs, attrs);
        self.step_parts(model, &parts, attrs, proposal, stop, rng)
    }

    /// One time step with parts built beforehand ([`StergmParts::new`] with
    /// the same model, coefficients and attributes): the chain of
    /// [`step`](Self::step).
    pub fn step_parts(
        &mut self,
        model: &StergmModel,
        parts: &StergmParts,
        attrs: &Attributes,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> u32 {
        self.run(&mut PartsScorer::new(model, parts, attrs), proposal, stop, rng)
    }

    /// One time step scored by `scorer` instead of a model's parts: returns the
    /// number of MH proposals.
    pub fn step_scored(
        &mut self,
        scorer: &mut impl Score,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> u32 {
        self.run(scorer, proposal, stop, rng)
    }

    /// One time step of a separable STERGM drawn in two independent parts:
    /// formation on the non-edges of y0, persistence on its edges. tergm runs
    /// one chain over both; given y0 the two are independent, so each can be
    /// drawn on its own:
    /// - persistence, which must be dyad-independent, exactly: each edge of y0
    ///   persists with probability logistic(eta), one Bernoulli per edge;
    /// - formation exactly by Poisson thinning if every formation term can be
    ///   drawn that way ([`crate::draw_dyadindep_thinned`]); otherwise by MCMC
    ///   over the non-edges of y0 alone (TNT on them), for as long as `stop`
    ///   says ([`PerNode`] makes the work grow with the population).
    ///
    /// The target is the step's distribution, which tergm's chain reaches only
    /// if it runs long enough; the draws are not tergm's. Returns the number of
    /// formation proposals (0 for an exact draw).
    ///
    /// # Errors
    ///
    /// If the model has no persistence model, or a dyad-dependent one.
    pub fn step_separable(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attrs: &Attributes,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> Result<u32, Error> {
        let parts = StergmParts::new(model, coefs, attrs);
        self.step_separable_parts(model, &parts, attrs, stop, rng)
    }

    /// [`step_separable`](Self::step_separable) with parts built beforehand.
    ///
    /// # Errors
    ///
    /// As [`step_separable`](Self::step_separable).
    pub fn step_separable_parts(
        &mut self,
        model: &StergmModel,
        parts: &StergmParts,
        attrs: &Attributes,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> Result<u32, Error> {
        let (Some(pm), Some(pp)) = (&model.persistence, parts.persistence()) else {
            return Err(Error::Unsupported("a separable step needs a persistence model"));
        };
        if !pm.is_dyad_independent() {
            return Err(Error::Unsupported("a separable step needs a dyad-independent persistence model"));
        }
        let n_mh = if model.formation.terms().all(|t| t.split().is_some()) {
            let coefs = parts.formation().coefs();
            let mut draw = Network::new(self.n_nodes());
            crate::draw_dyadindep_thinned(&mut draw, &model.formation, coefs, attrs, rng)?;
            for &dyad in draw.edges() {
                if !self.y.contains(dyad) {
                    self.toggle(&Toggle { dyad, in_network: false, in_discord: false, logratio: 0.0 });
                }
            }
            0
        } else {
            self.chain(&mut PartsScorer::new(model, parts, attrs), &FormationTnt, stop, rng)
        };
        // the edges of y0 are those of y not formed in this step
        let ctx = Context { degrees: self.pers.degrees(), attrs };
        let mut scratch = vec![0.0; pm.len()];
        let kept: Vec<(Dyad, f64)> = self
            .y
            .edges()
            .iter()
            .filter(|&&d| !self.discord.contains(d))
            .map(|&d| (d, logistic(pp.eta(pm, &ctx, d, true, &mut scratch))))
            .collect();
        for (dyad, p) in kept {
            if rng.unif() >= p {
                self.toggle(&Toggle { dyad, in_network: true, in_discord: false, logratio: 0.0 });
            }
        }
        self.end_step();
        Ok(n_mh)
    }

    fn run(
        &mut self,
        scorer: &mut impl Score,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> u32 {
        let step = self.chain(scorer, proposal, stop, rng);
        self.end_step();
        step
    }

    /// The within-step chain, without the end of the step.
    fn chain(
        &mut self,
        scorer: &mut impl Score,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> u32 {
        let mut step = 0;
        stop.start(self);
        loop {
            let before = self.discord.n_edges();
            let toggle = proposal.propose(self, rng);
            let cutoff = scorer.score(self, &toggle) + toggle.logratio;
            if cutoff >= 0.0 || rng.unif().ln() < cutoff {
                self.toggle(&toggle);
            }
            let increment = self.discord.n_edges() as f64 - before as f64;
            let done = stop.after(step, increment, rng);
            step += 1;
            if done {
                break;
            }
        }
        step
    }

    fn toggle(&mut self, toggle: &Toggle) {
        let side = if toggle.in_y0() { &mut self.pers } else { &mut self.form };
        side.toggle(toggle.dyad, toggle.in_network);
        self.y.toggle(toggle.dyad, toggle.in_network);
        self.discord.toggle(toggle.dyad, toggle.in_discord);
    }

    /// End of step, y0 <- y: y | y0 loses the dyads dissolved in the step,
    /// y & y0 gains the ones formed.
    fn end_step(&mut self) {
        while let Some(dyad) = self.discord.pop_first() {
            if self.y.contains(dyad) {
                self.pers.toggle(dyad, false);
            } else {
                self.form.toggle(dyad, true);
            }
        }
    }
}

/// The nodes of `0..n` other than `deleted`, in order.
///
/// # Errors
///
/// If an id of `deleted` is outside `0..n` or repeated.
pub(crate) fn kept_nodes(n: usize, deleted: &[u32]) -> Result<Vec<u32>, Error> {
    let mut gone = vec![false; n];
    for &id in deleted {
        if id as usize >= n || gone[id as usize] {
            return Err(Error::InvalidNode(id));
        }
        gone[id as usize] = true;
    }
    Ok((0..n).filter(|&v| !gone[v]).map(|v| v as u32).collect())
}

/// The log acceptance odds of a toggle, before its proposal ratio: the linear
/// predictor of its change statistics, on y & y0 with the persistence model
/// for a dyad of y0, on y | y0 with the formation model otherwise (on y
/// without persistence), negated when it removes an edge.
pub trait Score {
    /// The log odds of `toggle` on `dn`.
    fn score(&mut self, dn: &DynNet, toggle: &Toggle) -> f64;
}
