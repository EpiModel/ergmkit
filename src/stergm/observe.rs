//! Watching the within-step chain.

use super::{DynNet, StopRule};

/// Sees the within-step chain after every proposal (diagnostics). The unit
/// type `()` sees nothing, at no cost.
pub trait Observer {
    /// After proposal `step` (1-based count), with `accepted` toggles so far.
    fn after(&mut self, step: u32, dn: &DynNet, accepted: u32, stop: &dyn StopRule);

    /// After the last proposal, before the step's end resets the discord set.
    fn finish(&mut self, step: u32, dn: &DynNet, accepted: u32, stop: &dyn StopRule);
}

impl Observer for () {
    #[inline]
    fn after(&mut self, _: u32, _: &DynNet, _: u32, _: &dyn StopRule) {}

    #[inline]
    fn finish(&mut self, _: u32, _: &DynNet, _: u32, _: &dyn StopRule) {}
}

/// One row of a [`Trace`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TraceRow {
    /// Proposals so far.
    pub step: u32,
    /// Dyads toggled an odd number of times (|y xor y0|).
    pub discord: usize,
    /// Edges of y.
    pub edges: usize,
    /// Toggles accepted so far.
    pub accepted: u32,
    /// The stopping rule's statistic.
    pub statistic: f64,
}

/// The chain recorded every `every` proposals and at the last one (the C
/// engine's `stergm_step_trace()`).
#[derive(Clone, Debug)]
pub struct Trace {
    every: u32,
    /// The rows.
    pub rows: Vec<TraceRow>,
    /// The proposal at which the stopping rule decided to stop, if it did.
    pub decided_at: Option<u32>,
}

impl Trace {
    /// A trace recorded every `every` proposals.
    ///
    /// # Panics
    ///
    /// If `every` is 0.
    pub fn every(every: u32) -> Self {
        assert!(every > 0, "Trace::every(0)");
        Self { every, rows: Vec::new(), decided_at: None }
    }

    fn record(&mut self, step: u32, dn: &DynNet, accepted: u32, stop: &dyn StopRule) {
        self.rows.push(TraceRow {
            step,
            discord: dn.discord.n_edges(),
            edges: dn.y.n_edges(),
            accepted,
            statistic: stop.statistic(),
        });
    }
}

impl Observer for Trace {
    fn after(&mut self, step: u32, dn: &DynNet, accepted: u32, stop: &dyn StopRule) {
        if step % self.every == 0 {
            self.record(step, dn, accepted, stop);
        }
    }

    fn finish(&mut self, step: u32, dn: &DynNet, accepted: u32, stop: &dyn StopRule) {
        if self.rows.last().is_none_or(|row| row.step != step) {
            self.record(step, dn, accepted, stop);
        }
        self.decided_at = stop.decided_at();
    }
}
