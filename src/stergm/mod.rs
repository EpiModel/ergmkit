//! Separable temporal ERGMs, one time step at a time.
//!
//! tergm's `~ Form(formation) + Persist(persistence)` with its within-step
//! MCMC (`MCMCDyn1Step`): a [`Proposal`] (tergm's `discordTNT`) and a
//! [`StopRule`] (tergm's adaptive rule). Without a persistence model, the
//! formation model alone on the current network: EpiModel's duration-1
//! networks.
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

mod observe;
mod proposal;
mod stop;
mod weighted;

pub use observe::{Observer, Trace, TraceRow};
pub use proposal::{DiscordTnt, Proposal, Toggle};
pub use stop::{FixedSteps, StopRule, TergmControl, TergmStop};
pub use weighted::WeightedTnt;

use crate::dyadindep::{DrawCache, draw_dyadindep_cached};
use crate::network::{DegreeNetwork, Network};
use crate::term::Context;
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

    fn change_len(&self) -> usize {
        self.formation.len().max(self.persistence.as_ref().map_or(0, Model::len))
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
        const GONE: u32 = u32::MAX;
        let n = self.n_nodes();
        let mut new_id = vec![0; n as usize];
        for &id in ids {
            if id >= n || new_id[id as usize] == GONE {
                return Err(Error::InvalidNode(id));
            }
            new_id[id as usize] = GONE;
        }
        let mut next = 0;
        for id in &mut new_id {
            if *id != GONE {
                *id = next;
                next += 1;
            }
        }
        let kept: Vec<Dyad> = self
            .y
            .edges()
            .iter()
            .filter_map(|d| {
                let (i, j) = (new_id[d.low() as usize], new_id[d.high() as usize]);
                (i != GONE && j != GONE).then(|| Dyad::new(i, j))
            })
            .collect();
        let draw_cache = std::mem::take(&mut self.draw_cache);
        *self = Self { draw_cache, ..Self::new(n - ids.len() as u32, kept) };
        Ok(())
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
        self.form.copy_from(&self.y);
        self.pers.copy_from(&self.y);
        (removed, added)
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
        self.form.copy_from(&self.y);
        self.pers.copy_from(&self.y);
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
        self.form.copy_from(&self.y);
        self.pers.copy_from(&self.y);
        Ok(candidates)
    }

    /// One time step: returns the number of MH proposals.
    pub fn step(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attrs: &Attributes,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> u32 {
        self.step_observed(model, coefs, attrs, proposal, stop, rng, &mut ())
    }

    /// [`step`](Self::step), shown to `observer` after every proposal. The
    /// chain is the same, draw for draw.
    #[allow(clippy::too_many_arguments)]
    pub fn step_observed(
        &mut self,
        model: &StergmModel,
        coefs: &StergmCoefs,
        attrs: &Attributes,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
        observer: &mut impl Observer,
    ) -> u32 {
        self.run(&mut Scorer::new(model, coefs, attrs), proposal, stop, rng, observer)
    }

    /// One time step scored by `scorer` instead of a model's terms (a compiled
    /// model, [`CompiledStergm`](crate::CompiledStergm)): returns the number of
    /// MH proposals.
    pub fn step_scored(
        &mut self,
        scorer: &mut impl Score,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
    ) -> u32 {
        self.run(scorer, proposal, stop, rng, &mut ())
    }

    fn run(
        &mut self,
        scorer: &mut impl Score,
        proposal: &impl Proposal,
        stop: &mut impl StopRule,
        rng: &mut Rng,
        observer: &mut impl Observer,
    ) -> u32 {
        let mut accepted = 0;
        let mut step = 0;
        stop.start();
        loop {
            let before = self.discord.n_edges();
            let toggle = proposal.propose(self, rng);
            let cutoff = scorer.score(self, &toggle) + toggle.logratio;
            if cutoff >= 0.0 || rng.unif().ln() < cutoff {
                self.toggle(&toggle);
                accepted += 1;
            }
            let increment = self.discord.n_edges() as f64 - before as f64;
            let done = stop.after(step, increment, rng);
            step += 1;
            observer.after(step, self, accepted, stop);
            if done {
                break;
            }
        }
        observer.finish(step, self, accepted, stop);
        self.end_step();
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

/// The log acceptance odds of a toggle, before its proposal ratio: the linear
/// predictor of its change statistics, on y & y0 with the persistence model
/// for a dyad of y0, on y | y0 with the formation model otherwise (on y
/// without persistence), negated when it removes an edge.
pub trait Score {
    /// The log odds of `toggle` on `dn`.
    fn score(&mut self, dn: &DynNet, toggle: &Toggle) -> f64;
}

/// [`Score`] from a model's terms. Keeps the change buffer of a step.
struct Scorer<'a> {
    model: &'a StergmModel,
    coefs: &'a StergmCoefs,
    attrs: &'a Attributes,
    // zero between calls
    changes: Vec<f64>,
}

impl<'a> Scorer<'a> {
    fn new(model: &'a StergmModel, coefs: &'a StergmCoefs, attrs: &'a Attributes) -> Self {
        Self { model, coefs, attrs, changes: vec![0.0; model.change_len()] }
    }
}

impl Score for Scorer<'_> {
    #[inline]
    fn score(&mut self, dn: &DynNet, toggle: &Toggle) -> f64 {
        let (degrees, model, coefs) = match (&self.model.persistence, &self.coefs.persistence) {
            (Some(pm), Some(pc)) if toggle.in_y0() => (dn.pers.degrees(), pm, pc),
            (Some(_), Some(_)) => (dn.form.degrees(), &self.model.formation, &self.coefs.formation),
            _ => (dn.y.degrees().expect("degrees tracked"), &self.model.formation, &self.coefs.formation),
        };
        let changes = &mut self.changes[..model.len()];
        model.add_change(&Context { degrees, attrs: self.attrs }, toggle.dyad, toggle.in_network, changes);
        let ip = coefs.eta(changes);
        changes.fill(0.0);
        if toggle.in_network { -ip } else { ip }
    }
}
