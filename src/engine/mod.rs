//! The algorithms that run on a compiled model: tergm's time step, the
//! separable step and the exact draws.
//!
//! tergm's `~ Form(formation) + Persist(persistence)` with its within-step
//! MCMC (`MCMCDyn1Step`): a proposal (tergm's `discordTNT`) and a stopping
//! rule ([`Stop`]: tergm's adaptive rule, or a number of proposals). Without a
//! persistence model, the formation model alone on the current network:
//! EpiModel's duration-1 networks. [`DynamicNetwork::step_separable`] draws the
//! two parts separately instead: persistence exactly, formation exactly or by
//! MCMC over the non-edges of y0. [`DynamicNetwork::draw_exact`] replaces the
//! network with an exact draw from a dyad-independent model.
//!
//! With y0 the network at the start of the step and y the current one, a
//! [`DynamicNetwork`] keeps:
//! - y, with its degrees;
//! - the discord set y xor y0 (the dyads toggled an odd number of times);
//! - the degrees of y | y0, where formation statistics are evaluated, and of
//!   y & y0, where persistence statistics are: two `Degrees`, without these
//!   networks' edges, which follow from y and the discord set.
//!
//! Between steps, the discord set is empty and the three degree sequences are
//! equal.
//!
//! y, y0 and the discord set are the notation of `DESIGN.md`'s table.

pub(crate) mod dyadindep;
mod proposal;
mod scorer;
mod stop;
pub(crate) mod thinning;

pub(crate) use proposal::{DiscordTnt, FormationTnt, Proposal, Toggle};
pub(crate) use stop::Stop;
pub use stop::{StopControl, TergmControl};

use crate::Draw;
use crate::compile::parts::StergmEtaParts;
use crate::compile::term::NetworkView;
use crate::math::logistic;
use crate::network::{Degrees, Network};
use crate::{Attributes, Dyad, Error, EtaParts, Model, StergmModel};
use dyadindep::{DrawCache, draw_dyadindep_cached};
use rand::{Rng, RngExt};
use scorer::PartsScorer;

/// A network evolving in discrete time (see the module documentation).
#[derive(Clone, Debug)]
pub(crate) struct DynamicNetwork {
    y: Network,
    discord: Network,
    formation: Degrees,
    persistence: Degrees,
    /// Where the separable step draws its exact formation: kept between
    /// steps for its allocation, its edges mean nothing.
    drawn: Network,
}

impl DynamicNetwork {
    /// A network on `n_nodes` nodes with `edges` (distinct dyads), added in
    /// order.
    pub(crate) fn new(n_nodes: u32, edges: impl IntoIterator<Item = Dyad>) -> Self {
        Self::of(Network::from_edges(n_nodes, edges))
    }

    /// A network evolving from `y`.
    pub(crate) fn of(mut y: Network) -> Self {
        y.track_degrees();
        let formation = Degrees::of(&y);
        let persistence = Degrees::of(&y);
        Self {
            discord: Network::new(y.n_nodes()),
            drawn: Network::new(y.n_nodes()),
            y,
            formation,
            persistence,
        }
    }

    /// The degrees of y | y0, where formation statistics are evaluated.
    pub(crate) fn formation_degrees(&self) -> &[u32] {
        self.formation.degrees()
    }

    /// The degrees of y & y0, where persistence statistics are evaluated.
    pub(crate) fn persistence_degrees(&self) -> &[u32] {
        self.persistence.degrees()
    }

    /// The current network.
    pub(crate) fn network(&self) -> &Network {
        &self.y
    }

    /// The discord set y xor y0.
    #[cfg(test)]
    pub(crate) fn discord(&self) -> &Network {
        &self.discord
    }

    /// Number of nodes.
    pub(crate) fn n_nodes(&self) -> u32 {
        self.y.n_nodes()
    }

    /// Deletes nodes between time steps: their edges go, and the remaining
    /// ids shift down to stay contiguous (node k becomes k - #{deleted ids <
    /// k}), like EpiModel's `tergmLite` `delete_vertices()`.
    ///
    /// # Errors
    ///
    /// If an id is outside the network or repeated (then nothing changes).
    #[cfg(test)]
    pub(crate) fn delete_nodes(&mut self, ids: &[u32]) -> Result<(), Error> {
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
        *self = Self::new(kept.len() as u32, edges);
    }

    /// Adds `n_add` nodes without edges between time steps, ids
    /// `n_nodes..n_nodes + n_add`, like EpiModel's `add_vertices()`.
    pub(crate) fn add_nodes(&mut self, n_add: u32) {
        self.y.add_nodes(n_add);
        self.discord.add_nodes(n_add);
        self.drawn.add_nodes(n_add);
        self.formation.add_nodes(n_add);
        self.persistence.add_nodes(n_add);
    }

    /// After y was replaced between steps: y | y0 and y & y0 become y.
    fn reset_degrees(&mut self) {
        self.formation.copy_from(&self.y);
        self.persistence.copy_from(&self.y);
    }

    /// Replaces the edges with an exact draw from the dyad-independent `model`
    /// (with its `parts`), in place of a time step (duration-1 networks): by
    /// node types with the hazards of `cache`, or by Poisson thinning on the
    /// parts. Returns the number of node types, or of candidate pairs.
    ///
    /// # Errors
    ///
    /// If `model` cannot be drawn that way: see [`can_draw`].
    pub(crate) fn draw_exact(
        &mut self,
        model: &Model,
        parts: &EtaParts,
        attributes: &Attributes,
        draw: Draw,
        cache: &mut DrawCache,
        rng: &mut (impl Rng + ?Sized),
    ) -> Result<u64, Error> {
        let n = match draw {
            Draw::Types => {
                draw_dyadindep_cached(&mut self.y, model, parts.coefs(), attributes, rng, cache)?
                    .into()
            }
            Draw::Thinning => thinning::draw_thinned(&mut self.y, model, parts, attributes, rng)?,
        };
        self.reset_degrees();
        Ok(n)
    }

    /// One time step of tergm's chain (`proposal`, `stop`) on the model's
    /// `parts`: returns the number of MH proposals.
    pub(crate) fn step_chain(
        &mut self,
        model: &StergmModel,
        parts: &StergmEtaParts,
        attributes: &Attributes,
        proposal: &impl Proposal,
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
    ) -> u32 {
        self.step_chain_observed(model, parts, attributes, proposal, stop, rng, |_, _| {})
    }

    /// [`step_chain`](Self::step_chain), calling `observe(k, self)` after the
    /// k-th proposal (from 1), before the end of the step: the calibration
    /// reads the step's state after each candidate's number of proposals.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn step_chain_observed(
        &mut self,
        model: &StergmModel,
        parts: &StergmEtaParts,
        attributes: &Attributes,
        proposal: &impl Proposal,
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
        mut observe: impl FnMut(u32, &Self),
    ) -> u32 {
        let n_proposals = self.chain(
            &mut PartsScorer::new(model, parts, attributes),
            proposal,
            stop,
            rng,
            &mut observe,
        );
        self.end_step();
        n_proposals
    }

    /// One time step of a separable STERGM drawn in two independent parts:
    /// formation on the non-edges of y0, persistence on its edges. tergm runs
    /// one chain over both; given y0 the two are independent, so each can be
    /// drawn on its own:
    /// - persistence, which must be dyad-independent, exactly: each edge of y0
    ///   persists with probability logistic(eta), one Bernoulli per edge;
    /// - formation exactly by Poisson thinning if every formation term can be
    ///   drawn that way; otherwise by MCMC over the non-edges of y0 alone (TNT
    ///   on them), for as long as `stop` says.
    ///
    /// The target is the step's distribution, which tergm's chain reaches only
    /// if it runs long enough; the draws are not tergm's. Returns the number of
    /// formation proposals (0 for an exact draw).
    ///
    /// # Errors
    ///
    /// If the exact formation draw's rate of candidates is too large (see
    /// [`thinning::draw_thinned`]): it draws into a network of its own, so the
    /// step is then left undone.
    ///
    /// # Panics
    ///
    /// If the model has no persistence model; in a debug build, if it has a
    /// dyad-dependent one. [`can_step_separably`] checks both.
    pub(crate) fn step_separable(
        &mut self,
        model: &StergmModel,
        parts: &StergmEtaParts,
        attributes: &Attributes,
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
    ) -> Result<u32, Error> {
        self.step_separable_observed(model, parts, attributes, stop, rng, |_, _| {})
    }

    /// [`step_separable`](Self::step_separable), calling `observe(k, self)`
    /// after the k-th proposal of the formation chain (from 1), before
    /// persistence is drawn (never for a formation drawn exactly).
    pub(crate) fn step_separable_observed(
        &mut self,
        model: &StergmModel,
        parts: &StergmEtaParts,
        attributes: &Attributes,
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
        mut observe: impl FnMut(u32, &Self),
    ) -> Result<u32, Error> {
        let (Some(persistence), Some(persistence_parts)) =
            (&model.persistence, parts.persistence())
        else {
            panic!("a separable step needs a persistence model");
        };
        debug_assert!(
            persistence.is_dyad_independent(),
            "a separable step needs a dyad-independent persistence model"
        );
        let n_mh = if thinning::can_draw(&model.formation) {
            self.form_exactly(&model.formation, parts.formation(), attributes, rng)?;
            0
        } else {
            self.form_by_chain(model, parts, attributes, stop, rng, &mut observe)
        };
        self.dissolve_exactly(persistence, persistence_parts, attributes, rng);
        self.end_step();
        Ok(n_mh)
    }

    /// The formation of a separable step, drawn exactly by thinning: the
    /// drawn dyads that are not edges of y0 are formed.
    fn form_exactly(
        &mut self,
        formation: &Model,
        parts: &EtaParts,
        attributes: &Attributes,
        rng: &mut (impl Rng + ?Sized),
    ) -> Result<(), Error> {
        thinning::draw_thinned(&mut self.drawn, formation, parts, attributes, rng)?;
        for k in 0..self.drawn.n_edges() {
            let dyad = self.drawn.edges()[k];
            if !self.y.contains(dyad) {
                self.toggle_dyad(dyad, false, false);
            }
        }
        Ok(())
    }

    /// The formation of a separable step by MCMC over the non-edges of y0,
    /// for as long as `stop` says: returns the number of proposals. None if
    /// y0 has no non-edge: there is nothing to form, and [`FormationTnt`]
    /// would have no dyad to propose.
    fn form_by_chain(
        &mut self,
        model: &StergmModel,
        parts: &StergmEtaParts,
        attributes: &Attributes,
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
        observe: &mut impl FnMut(u32, &Self),
    ) -> u32 {
        let n = u64::from(self.n_nodes());
        if self.y.n_edges() as u64 == n * (n - 1) / 2 {
            return 0;
        }
        self.chain(
            &mut PartsScorer::new(model, parts, attributes),
            &FormationTnt,
            stop,
            rng,
            observe,
        )
    }

    /// The persistence of a separable step, drawn exactly: each edge of y0
    /// (an edge of y not formed in this step) persists with probability
    /// logistic(eta), one Bernoulli per edge, in y's order.
    fn dissolve_exactly(
        &mut self,
        persistence: &Model,
        parts: &EtaParts,
        attributes: &Attributes,
        rng: &mut (impl Rng + ?Sized),
    ) {
        let network_view = NetworkView {
            degrees: self.persistence.degrees(),
            attributes,
        };
        let mut changes = vec![0.0; persistence.len()];
        let kept: Vec<(Dyad, f64)> = self
            .y
            .edges()
            .iter()
            .filter(|&&d| !self.discord.contains(d))
            .map(|&d| {
                (
                    d,
                    logistic(parts.eta(persistence, &network_view, d, true, &mut changes)),
                )
            })
            .collect();
        for (dyad, p) in kept {
            if !rng.random_bool(p) {
                self.toggle_dyad(dyad, true, false);
            }
        }
    }

    /// The within-step chain, without the end of the step, calling
    /// `observe(k, self)` after the k-th proposal.
    fn chain(
        &mut self,
        scorer: &mut PartsScorer<'_>,
        proposal: &impl Proposal,
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
        observe: &mut impl FnMut(u32, &Self),
    ) -> u32 {
        let mut n_proposals = 0;
        stop.start(self.n_nodes());
        loop {
            let before = self.discord.n_edges();
            let toggle = proposal.propose(self, rng);
            let cutoff = scorer.score(self, &toggle) + toggle.logratio;
            if cutoff >= 0.0 || rng.random_bool(cutoff.exp()) {
                self.toggle(&toggle);
            }
            let increment = self.discord.n_edges() as f64 - before as f64;
            let done = stop.after(n_proposals, increment, rng);
            n_proposals += 1;
            observe(n_proposals, self);
            if done {
                break;
            }
        }
        n_proposals
    }

    fn toggle(&mut self, toggle: &Toggle) {
        self.toggle_dyad(toggle.dyad, toggle.in_network, toggle.in_discord);
    }

    /// Toggles `dyad`, an edge of y if `in_network`, toggled earlier in the
    /// step if `in_discord`: in y, in the discord set, and in the degrees of
    /// y & y0 for a dyad of y0, of y | y0 otherwise.
    fn toggle_dyad(&mut self, dyad: Dyad, in_network: bool, in_discord: bool) {
        // a dyad of y0: an edge of y not toggled, or a non-edge that was
        let in_y0 = in_network != in_discord;
        let side = if in_y0 {
            &mut self.persistence
        } else {
            &mut self.formation
        };
        side.toggle(dyad, in_network);
        self.y.toggle(dyad, in_network);
        self.discord.toggle(dyad, in_discord);
    }

    /// End of step, y0 <- y: y | y0 loses the dyads dissolved in the step,
    /// y & y0 gains the ones formed.
    fn end_step(&mut self) {
        while let Some(dyad) = self.discord.pop_first() {
            if self.y.contains(dyad) {
                self.persistence.toggle(dyad, false);
            } else {
                self.formation.toggle(dyad, true);
            }
        }
    }
}

/// Whether `model` can be drawn exactly by `draw`: dyad-independent, and for a
/// draw by types, categorical attributes only.
///
/// # Errors
///
/// [`Error::NotDyadIndependent`] or [`Error::NumericAttributes`].
pub(crate) fn can_draw(model: &Model, draw: Draw) -> Result<(), Error> {
    match draw {
        Draw::Thinning if thinning::can_draw(model) => Ok(()),
        Draw::Thinning => Err(Error::NotDyadIndependent),
        Draw::Types => dyadindep::can_draw(model),
    }
}

/// Whether `model` can step separably: a dyad-independent persistence model.
///
/// # Errors
///
/// [`Error::Unsupported`] saying why.
pub(crate) fn can_step_separably(model: &StergmModel) -> Result<(), Error> {
    match &model.persistence {
        None => Err(Error::Unsupported(
            "a separable step needs a persistence model",
        )),
        Some(p) if !p.is_dyad_independent() => Err(Error::Unsupported(
            "a separable step needs a dyad-independent persistence model",
        )),
        Some(_) => Ok(()),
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
