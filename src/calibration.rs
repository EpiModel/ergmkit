//! Calibrating how many proposals per node a compiled model's time step needs
//! ([`CompiledStergm::calibrate`](crate::CompiledStergm::calibrate)).
//!
//! How many proposals a step needs is a property of the model (its density,
//! its degree terms, how fast its edges turn over). Per node, what a flow needs
//! is about the same across sizes with similar dynamics per node, but a larger
//! network can test more flows, which may raise the threshold.
//!
//! The calibration measures that number of proposals from the model's
//! current network: many independent steps with a reference number of
//! proposals per node, large enough for the step to have converged, each read
//! on the way after each number of a ladder of candidates, and after each
//! candidate times a safety factor. With a fixed number of proposals, a step
//! with fewer is exactly the start of one with more (the same random numbers in
//! the same order), so a step's state after c proposals per node is a step at
//! c, and one run per replicate gives the reference and every candidate. A
//! candidate is equivalent to the reference when the mean of every flow of its
//! steps (below) is, by two one-sided tests (TOST) with a margin relative to
//! the reference's mean, on the differences of the flows within each replicate
//! (a paired test, since a candidate and the reference come from the same
//! steps). The chain forgets its path quickly: on EpiModelHIV-p's networks the
//! differences vary as much as for independent steps, so the pairing changes
//! little.
//!
//! The threshold is the smallest candidate of the ladder from which every
//! number read, up to that candidate times the safety factor, is equivalent.
//! The threshold times that factor is the recommendation: a number read and
//! found equivalent, or one making the reference's number of proposals. There
//! is none when it exceeds the reference.
//!
//! Failures above the initial recommendation are retested once on fresh steps,
//! on the flows the first set tested, against the second set's own reference. A
//! pass there counts as a pass when deciding again. The threshold must exceed
//! every repeated failure.
//!
//! In the separable step, persistence is drawn after the formation chain, and
//! the same way whatever the chain's length: each candidate reuses the
//! reference's dissolutions. The report includes them, but only tested
//! formation flows determine the threshold; with none (a chain with nothing to
//! form, for instance), no candidate passes and there is no recommendation.
//!
//! A step from y0 to y1 is summarized by its flows. tergm evaluates the
//! formation statistics on y0 | y1 and the persistence statistics on y0 & y1,
//! so:
//! - each formation statistic gives the formations it counts: its change from
//!   y0 to y0 | y1;
//! - each persistence statistic gives the dissolutions it counts: its change
//!   from y0 & y1 to y0. Without a persistence model, the formation model's
//!   statistics count the dissolutions: its edges turn over too.
//!
//! A chain stopped too early forms and dissolves too little, so its flows fall
//! short of the reference's.
//!
//! A flow is tested only if the replicates can resolve it: its mean must not
//! be 0, and the confidence interval of an equivalent candidate must take at
//! most a third of the margin on either side, for independent steps (the
//! paired interval is narrower, so this is conservative). A candidate as good
//! as the reference then fails a tested flow by chance with probability about
//! 0.1% (at `alpha` = 0.05), so that even with tens of tested flows the
//! decision is rarely moved by chance. The other flows, rare levels for
//! instance, are reported but left out of the decision; [`Flow::needed`] says
//! how many replicates would test them.
//!
//! Why every number from the threshold to the recommendation must pass: more
//! proposals need not bring each mean flow closer to the reference's (on two
//! nodes with `edges` at 0, every proposal is accepted and the formations
//! alternate with the number of proposals), so a lone pass does not show that
//! the candidate is enough. A candidate large enough can still fail by chance,
//! more likely as the tested flows are many and the numbers read share the
//! reference's sampling error: within that range it moves the recommendation
//! up, or leaves none. A reference too short goes undetected when a candidate
//! is close to it.
//!
//! The code follows these stages.
//! [`CompiledStergm::calibrate`](crate::CompiledStergm::calibrate) checks that
//! its sampler makes proposals and calls `Calibration::run`, which takes the
//! flows of a step (`Flows`), makes the replicates (`Steps::replicate`: one
//! step, read at every number on the way to the reference), accumulates
//! their moments (`Tally`), decides (`Calibration::report`) and retests
//! (`CalibrationReport::retest`).
//!
//! With the `serde` feature, the settings read and write as data (JSON, for
//! instance; reading does not check them, [`Calibration::validate`] does) and
//! the report writes. A report is not read back: its NaN bounds, of a flow
//! whose mean is 0, have no JSON number (`serde_json` writes them `null`).

use crate::compile::term::NetworkView;
use crate::engine::{DiscordTnt, Stop, proposals_of};
use crate::math::normal_upper_quantile;
use crate::network::Network;
use crate::{
    Attributes, DynamicNetwork, Error, Model, ModelSpec, StergmEtaParts, StergmModel, StopControl,
};
use rand::Rng;
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

/// The settings of a calibration.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(default, deny_unknown_fields)
)]
pub struct Calibration {
    /// The candidate numbers of proposals per node, increasing, below the
    /// reference. None may make as many proposals as the reference on the
    /// model's network.
    pub ladder: Vec<f64>,
    /// The reference's number of proposals per node, large enough for the
    /// step to have converged.
    pub reference: f64,
    /// The number of independent steps, each read at every candidate and at
    /// the reference (at least 2). A retest takes as many again.
    pub replicates: u32,
    /// The equivalence margin, relative to the reference's mean flow: 0.05
    /// for 5%.
    pub margin: f64,
    /// The nominal level of each of the two one-sided tests, in (0, 0.5), on
    /// one flow at one number: not a bound on the risk of too small a
    /// recommendation.
    pub alpha: f64,
    /// The recommendation is the threshold times this factor, at least 1. Each
    /// candidate times it, below the reference, is read too, and every number
    /// from the threshold to the recommendation passes.
    pub safety: f64,
}

impl Default for Calibration {
    /// Candidates every 1/8 from 1/8 to 4 proposals per node; a reference of
    /// 16; 4,000 replicates; a 5% margin; tests at 5%; a safety factor of 2
    /// (so up to 8 per node is read).
    fn default() -> Self {
        Self {
            ladder: (1..=32).map(|k| f64::from(k) / 8.0).collect(),
            reference: 16.0,
            replicates: 4_000,
            margin: 0.05,
            alpha: 0.05,
            safety: 2.0,
        }
    }
}

/// What a calibration found.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize))]
#[non_exhaustive]
#[must_use]
pub struct CalibrationReport {
    /// The flows of a step, with the reference's distribution.
    pub flows: Vec<Flow>,
    /// The candidates, in the ladder's order.
    pub candidates: Vec<Candidate>,
    /// The readings added for the safety factor, increasing: each candidate
    /// times `safety` that is below the reference, is no candidate (up to
    /// rounding) and makes fewer proposals than the reference.
    pub products: Vec<Candidate>,
    /// The smallest candidate from which every number read up to its
    /// recommendation passes, above every repeated failure, if any. A pass on
    /// the retest counts as a pass.
    pub threshold: Option<f64>,
    /// The recommended number of proposals per node: the threshold times the
    /// safety factor; `None` without a threshold, or if that exceeds the
    /// reference.
    pub per_node: Option<f64>,
}

/// A flow of the step, and its distribution under the reference.
///
/// A flow is the formations, or the dissolutions, that one statistic counts:
/// `statistic_index` is that statistic's zero-based position among the
/// statistics of the formation spec, or of the persistence spec (the formation
/// spec's without a persistence model), the order of their coefficients. The
/// crate does not name statistics: a caller labels a flow with its own name of
/// that statistic. With the `serde` feature a flow writes as
/// `{"direction": "dissolution", "statistic_index": 0, "mean": 41.2, "sd": 6.1,
/// "tested": true, "needed": 428}`.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize))]
#[non_exhaustive]
pub struct Flow {
    /// Whether the flow counts formations or dissolutions.
    pub direction: FlowDirection,
    /// The position of the flow's statistic in its spec, from 0.
    pub statistic_index: usize,
    /// The reference's mean over its steps.
    pub mean: f64,
    /// The reference's standard deviation over its steps.
    pub sd: f64,
    /// Whether this flow contributes to the calibration decision.
    pub tested: bool,
    /// The number of replicates that would resolve it; `None` if its mean is
    /// 0 (no relative margin).
    pub needed: Option<u64>,
}

/// What a flow counts: a step's formations or its dissolutions. As data (the
/// `serde` feature): `"formation"`, `"dissolution"`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[cfg_attr(feature = "serde", derive(Serialize), serde(rename_all = "lowercase"))]
pub enum FlowDirection {
    /// A formation statistic's change from y0 to y0 | y1.
    Formation,
    /// A persistence statistic's change from y0 & y1 to y0 (a formation
    /// statistic's, without a persistence model).
    Dissolution,
}

/// A candidate, or a candidate times the safety factor, and how its flows
/// compare with the reference's.
#[derive(Clone, Debug, PartialEq)]
#[cfg_attr(feature = "serde", derive(Serialize))]
#[non_exhaustive]
pub struct Candidate {
    /// The number of proposals per node.
    pub per_node: f64,
    /// Per flow: the candidate's mean.
    pub mean: Vec<f64>,
    /// Per flow: the lower bound of the (1 - 2 alpha) confidence interval of
    /// the mean difference with the reference within a replicate, relative to
    /// the reference's mean (NaN if it is 0).
    pub lower: Vec<f64>,
    /// Per flow: the upper bound.
    pub upper: Vec<f64>,
    /// Per flow: whether the interval is within the margin.
    pub equivalent: Vec<bool>,
    /// Whether every tested flow is equivalent, at least one being tested, on
    /// the first set of steps.
    pub passes: bool,
    /// Whether a failure above the initial recommendation passed on fresh
    /// steps, on the flows the first set tested; `None` if it was not retested.
    pub passes_retest: Option<bool>,
}

impl Calibration {
    /// Checks the settings, as
    /// [`CompiledStergm::calibrate`](crate::CompiledStergm::calibrate) does
    /// first.
    ///
    /// # Errors
    ///
    /// [`Error::InvalidControl`] saying which one is out of range.
    pub fn validate(&self) -> Result<(), Error> {
        let positive = |x: f64| x.is_finite() && x > 0.0;
        if self.ladder.is_empty() || !self.ladder.iter().all(|&c| positive(c)) {
            return Err(Error::InvalidControl(
                "calibration: the ladder must be finite positive numbers",
            ));
        }
        if self.ladder.windows(2).any(|w| w[0] >= w[1]) {
            return Err(Error::InvalidControl(
                "calibration: the ladder must be increasing",
            ));
        }
        if !positive(self.reference) {
            return Err(Error::InvalidControl(
                "calibration: the reference must be finite and positive",
            ));
        }
        if self.ladder.iter().any(|&c| c >= self.reference) {
            return Err(Error::InvalidControl(
                "calibration: the ladder must stay below the reference",
            ));
        }
        if self.replicates < 2 {
            return Err(Error::InvalidControl("calibration: at least 2 replicates"));
        }
        if !positive(self.margin) {
            return Err(Error::InvalidControl(
                "calibration: the margin must be finite and positive",
            ));
        }
        if !(self.alpha > 0.0 && self.alpha < 0.5) {
            return Err(Error::InvalidControl(
                "calibration: alpha must be in (0, 0.5)",
            ));
        }
        if !(self.safety.is_finite() && self.safety >= 1.0) {
            return Err(Error::InvalidControl(
                "calibration: the safety factor must be finite and at least 1",
            ));
        }
        Ok(())
    }

    /// Where `c` times `safety` is read: at a candidate's or the reference's
    /// number when only rounding separates them, else at the product itself.
    /// `None` above the reference.
    fn resolve_product(&self, c: f64) -> Option<f64> {
        let product = c * self.safety;
        let rounding = 4.0 * f64::EPSILON * product;
        // the nearest: an equal one wins, and none is below `c`, itself listed
        let setting = self
            .ladder
            .iter()
            .chain([&self.reference])
            .copied()
            .filter(|&x| product.is_finite() && (x - product).abs() <= rounding)
            .min_by(|a, b| (a - product).abs().total_cmp(&(b - product).abs()));
        let number = setting.unwrap_or(product);
        (number <= self.reference).then_some(number)
    }

    /// What is read below the reference on `n_nodes` nodes.
    pub(crate) fn readings(&self, n_nodes: u32) -> Readings {
        let recommendations: Vec<Option<f64>> = self
            .ladder
            .iter()
            .map(|&c| self.resolve_product(c))
            .collect();
        let reference_count = proposals_of(self.reference, n_nodes);
        let mut numbers: Vec<f64> = recommendations
            .iter()
            .flatten()
            .copied()
            .filter(|&product| proposals_of(product, n_nodes) < reference_count)
            .chain(self.ladder.iter().copied())
            .collect();
        numbers.sort_by(f64::total_cmp);
        numbers.dedup();
        Readings {
            numbers,
            recommendations,
        }
    }

    /// The flows of the reference's steps, and how those at each of `numbers`
    /// compare with them, from their moments and those of their differences
    /// with the reference within a replicate: the first `n_formation_flows`
    /// flows are formations, the others dissolutions. In the `separable` step,
    /// the dissolutions are the candidates' shared ones: reported, never
    /// tested.
    pub(crate) fn compare(
        &self,
        n_formation_flows: usize,
        separable: bool,
        reference: &Moments,
        numbers: &[f64],
        candidate_moments: &[Moments],
        differences: &[Moments],
    ) -> (Vec<Flow>, Vec<Candidate>) {
        let z = normal_upper_quantile(self.alpha);
        let r = f64::from(self.replicates);
        let flows: Vec<Flow> = (0..reference.mean.len())
            .map(|k| {
                let (direction, statistic_index) = if k < n_formation_flows {
                    (FlowDirection::Formation, k)
                } else {
                    (FlowDirection::Dissolution, k - n_formation_flows)
                };
                let (mean, sd) = (reference.mean[k], reference.var(k).sqrt());
                // replicates for an equivalent candidate's interval, z sd
                // sqrt(2 / r) each side, to take at most a third of the margin
                let needed = (mean != 0.0).then(|| {
                    let delta = self.margin * mean.abs();
                    (18.0 * (z * sd / delta).powi(2)).ceil().max(2.0) as u64
                });
                let is_shared = separable && direction == FlowDirection::Dissolution;
                Flow {
                    direction,
                    statistic_index,
                    mean,
                    sd,
                    tested: !is_shared && needed.is_some_and(|n| n <= u64::from(self.replicates)),
                    needed,
                }
            })
            .collect();
        let any_tested = flows.iter().any(|f| f.tested);
        let rows = numbers
            .iter()
            .zip(candidate_moments.iter().zip(differences))
            .map(|(&per_node, (c, d))| {
                let (mut lower, mut upper, mut equivalent) = (vec![], vec![], vec![]);
                for (k, flow) in flows.iter().enumerate() {
                    let se = (d.var(k) / r).sqrt();
                    let mean_difference = d.mean[k];
                    let (lo, hi) = if flow.mean == 0.0 {
                        (f64::NAN, f64::NAN)
                    } else {
                        (
                            (mean_difference - z * se) / flow.mean.abs(),
                            (mean_difference + z * se) / flow.mean.abs(),
                        )
                    };
                    lower.push(lo);
                    upper.push(hi);
                    equivalent.push(lo > -self.margin && hi < self.margin);
                }
                let passes = any_tested && tested_are_equivalent(&flows, &equivalent);
                Candidate {
                    per_node,
                    mean: c.mean.clone(),
                    lower,
                    upper,
                    equivalent,
                    passes,
                    passes_retest: None,
                }
            })
            .collect();
        (flows, rows)
    }

    /// The report on the reference's steps and on those at the numbers of
    /// `readings`, decided on these alone (see [`compare`](Self::compare)).
    pub(crate) fn report(
        &self,
        n_formation_flows: usize,
        separable: bool,
        reference: &Moments,
        readings: &Readings,
        candidate_moments: &[Moments],
        differences: &[Moments],
    ) -> CalibrationReport {
        let (flows, rows) = self.compare(
            n_formation_flows,
            separable,
            reference,
            &readings.numbers,
            candidate_moments,
            differences,
        );
        let (candidates, products) = rows
            .into_iter()
            .partition(|c| self.ladder.contains(&c.per_node));
        let mut report = CalibrationReport {
            flows,
            candidates,
            products,
            threshold: None,
            per_node: None,
        };
        report.decide(&readings.recommendations);
        report
    }
}

impl CalibrationReport {
    /// Judges the failures above the initial recommendation once more, on the
    /// rows that `second_set` reads at them (increasing), and decides again.
    pub(crate) fn retest(
        &mut self,
        recommendations: &[Option<f64>],
        second_set: impl FnOnce(&[f64]) -> Vec<Candidate>,
    ) {
        let Some(recommended) = self.per_node else {
            return;
        };
        let mut failed: Vec<f64> = self
            .candidates
            .iter()
            .chain(&self.products)
            .filter(|c| !c.passes && c.per_node > recommended)
            .map(|c| c.per_node)
            .collect();
        if failed.is_empty() {
            return;
        }
        failed.sort_by(f64::total_cmp);
        let second = second_set(&failed);
        for row in self.candidates.iter_mut().chain(&mut self.products) {
            row.passes_retest = second
                .iter()
                .find(|s| s.per_node.total_cmp(&row.per_node).is_eq())
                // the flows of the first set, so that none drops out
                .map(|s| tested_are_equivalent(&self.flows, &s.equivalent));
        }
        self.decide(recommendations);
    }

    /// Sets the threshold and the recommendation: the first candidate above
    /// every repeated failure from which each number read up to what it would
    /// recommend passes.
    fn decide(&mut self, recommendations: &[Option<f64>]) {
        let rows = || self.candidates.iter().chain(&self.products);
        let repeated_failure = rows()
            .filter(|c| c.passes_retest == Some(false))
            .map(|c| c.per_node)
            .fold(0.0, f64::max);
        let mut ladder = self.candidates.iter().zip(recommendations);
        let first = ladder.position(|(candidate, recommendation)| {
            // above the reference, the range runs to the last number read
            let end = recommendation.unwrap_or(f64::INFINITY);
            candidate.per_node > repeated_failure
                && rows()
                    .filter(|c| candidate.per_node <= c.per_node && c.per_node <= end)
                    .all(|c| c.passes || c.passes_retest == Some(true))
        });
        self.threshold = first.map(|i| self.candidates[i].per_node);
        self.per_node = first.and_then(|i| recommendations[i]);
    }
}

impl Calibration {
    /// Calibrates `steps` on `flows`: `replicates` steps from the current
    /// state, each read at every number on the way to the reference, the
    /// report, and as many steps again if a failure is to be retested.
    ///
    /// # Errors
    ///
    /// If the reference's number of proposals is not a valid count.
    pub(crate) fn run(
        &self,
        steps: &Steps<'_>,
        flows: &Flows<'_>,
        rng: &mut (impl Rng + ?Sized),
    ) -> Result<CalibrationReport, Error> {
        let n_nodes = steps.attributes.n_nodes() as u32;
        let readings = self.readings(n_nodes);
        let reference_count = proposals_of(self.reference, n_nodes);
        let mut stop = Stop::new(StopControl::Fixed(reference_count))?;
        let tally = self.tally(steps, flows, &readings.numbers, &mut stop, rng);
        let mut report = self.report(
            flows.formation.1,
            steps.separable,
            &tally.reference,
            &readings,
            &tally.candidates,
            &tally.differences,
        );
        report.retest(&readings.recommendations, |numbers| {
            let tally = self.tally(steps, flows, numbers, &mut stop, rng);
            let (_, rows) = self.compare(
                flows.formation.1,
                steps.separable,
                &tally.reference,
                numbers,
                &tally.candidates,
                &tally.differences,
            );
            rows
        });
        Ok(report)
    }

    /// The moments of the flows of `replicates` steps from the current state,
    /// each read at `numbers` (increasing) on the way to `stop`'s proposals.
    fn tally(
        &self,
        steps: &Steps<'_>,
        flows: &Flows<'_>,
        numbers: &[f64],
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
    ) -> Tally {
        // a step with fewer proposals is the start of one with more
        let n_nodes = steps.attributes.n_nodes() as u32;
        let checkpoints: Vec<u32> = numbers.iter().map(|&c| proposals_of(c, n_nodes)).collect();
        debug_assert!(checkpoints.is_sorted());
        let mut tally = Tally::new(flows.len(), checkpoints.len());
        let mut rows = vec![vec![0.0; flows.len()]; checkpoints.len()];
        let mut last = vec![0.0; flows.len()];
        let shared_from = steps.separable.then_some(flows.formation.1);
        for _ in 0..self.replicates {
            steps.replicate(flows, &checkpoints, stop, rng, &mut rows, &mut last);
            tally.add(&last, &mut rows, shared_from);
        }
        tally
    }
}

/// What a calibration reads below the reference on a network of some size.
pub(crate) struct Readings {
    /// The ladder's numbers and the added products, increasing.
    pub(crate) numbers: Vec<f64>,
    /// Per candidate of the ladder, what is recommended if it is the threshold.
    pub(crate) recommendations: Vec<Option<f64>>,
}

/// Whether every flow of `flows` that is tested is equivalent.
fn tested_are_equivalent(flows: &[Flow], equivalent: &[bool]) -> bool {
    flows.iter().zip(equivalent).all(|(f, &e)| e || !f.tested)
}

/// The flows of a step: the models whose first statistics count them (the
/// statistics after them are blocks), with the number of those statistics.
pub(crate) struct Flows<'a> {
    formation: (&'a Model, usize),
    dissolution: (&'a Model, usize),
}

impl<'a> Flows<'a> {
    /// The flows of `model`'s steps, one per statistic of its specs: the
    /// formation spec's, then the persistence spec's, or again the formation
    /// spec's without one (its edges turn over too).
    ///
    /// # Errors
    ///
    /// If a spec is invalid.
    pub(crate) fn of(
        model: &'a StergmModel,
        formation: &ModelSpec,
        persistence: Option<&ModelSpec>,
    ) -> Result<Self, Error> {
        let n_formation_flows = formation.n_stats()?;
        let n_dissolution_flows = persistence.unwrap_or(formation).n_stats()?;
        let dissolution = model.persistence.as_ref().unwrap_or(&model.formation);
        Ok(Self {
            formation: (&model.formation, n_formation_flows),
            dissolution: (dissolution, n_dissolution_flows),
        })
    }

    /// The number of flows.
    fn len(&self) -> usize {
        self.formation.1 + self.dissolution.1
    }

    /// Adds to `out` the flows of a step from `y0` to `y1`.
    fn add(&self, attributes: &Attributes, y0: &Network, y1: &Network, out: &mut [f64]) {
        add_flows(self.formation, self.dissolution, attributes, y0, y1, out);
    }
}

/// What a calibration steps: a compiled model's state and step.
pub(crate) struct Steps<'a> {
    pub(crate) model: &'a StergmModel,
    pub(crate) parts: &'a StergmEtaParts,
    pub(crate) attributes: &'a Attributes,
    /// The current state: every step starts from it, and it does not change.
    pub(crate) dynamic_network: &'a DynamicNetwork,
    pub(crate) proposal: &'a DiscordTnt,
    /// The separable step's formation chain, else tergm's chain.
    pub(crate) separable: bool,
}

impl Steps<'_> {
    /// One step from the current state, with `stop`'s proposals: its flows
    /// after each of `checkpoints` proposals (increasing) go to the matching
    /// row of `rows`, its flows at the end to `last`.
    fn replicate(
        &self,
        flows: &Flows<'_>,
        checkpoints: &[u32],
        stop: &mut Stop,
        rng: &mut (impl Rng + ?Sized),
        rows: &mut [Vec<f64>],
        last: &mut [f64],
    ) {
        let y0 = self.dynamic_network.network();
        let mut dynamic_network = self.dynamic_network.clone();
        for r in rows.iter_mut() {
            r.fill(0.0);
        }
        let mut next = 0;
        let observe = |k: u32, dynamic_network: &DynamicNetwork| {
            // candidates can round to the same number of proposals
            while next < checkpoints.len() && checkpoints[next] == k {
                flows.add(
                    self.attributes,
                    y0,
                    dynamic_network.network(),
                    &mut rows[next],
                );
                next += 1;
            }
        };
        if self.separable {
            // the formation chain: `CompiledStergm::calibrate` refuses a
            // formation drawn exactly, the only part of the step that can fail
            dynamic_network
                .step_separable_observed(
                    self.model,
                    self.parts,
                    self.attributes,
                    stop,
                    rng,
                    observe,
                )
                .expect("a formation chain, not an exact draw");
        } else {
            dynamic_network.step_chain_observed(
                self.model,
                self.parts,
                self.attributes,
                self.proposal,
                stop,
                rng,
                observe,
            );
        }
        last.fill(0.0);
        flows.add(self.attributes, y0, dynamic_network.network(), last);
    }
}

/// The running moments of the flows over the replicates: the reference's,
/// each candidate's, and each candidate's differences with the reference
/// within a replicate (`differences`). `candidate_minus_reference` holds
/// those differences themselves, for one candidate in the replicate being
/// added.
struct Tally {
    reference: Moments,
    candidates: Vec<Moments>,
    differences: Vec<Moments>,
    candidate_minus_reference: Vec<f64>,
}

impl Tally {
    /// No replicates yet, of `n_flows` flows and `n_candidates` candidates.
    fn new(n_flows: usize, n_candidates: usize) -> Self {
        Self {
            reference: Moments::new(n_flows),
            candidates: vec![Moments::new(n_flows); n_candidates],
            differences: vec![Moments::new(n_flows); n_candidates],
            candidate_minus_reference: vec![0.0; n_flows],
        }
    }

    /// Adds a replicate: the reference's flows `last` and each candidate's
    /// `rows`. With `shared_from` (the separable step), the candidates take
    /// the reference's flows from that one on: persistence is drawn after the
    /// formation chain, and the same way whatever its length.
    fn add(&mut self, last: &[f64], rows: &mut [Vec<f64>], shared_from: Option<usize>) {
        self.reference.add(last);
        for ((row, c), d) in rows
            .iter_mut()
            .zip(&mut self.candidates)
            .zip(&mut self.differences)
        {
            if let Some(k) = shared_from {
                row[k..].copy_from_slice(&last[k..]);
            }
            c.add(row);
            for ((x, &a), &b) in self
                .candidate_minus_reference
                .iter_mut()
                .zip(row.iter())
                .zip(last)
            {
                *x = a - b;
            }
            d.add(&self.candidate_minus_reference);
        }
    }
}

/// Running means and variances of the flows.
#[derive(Clone, Debug)]
pub(crate) struct Moments {
    n: u32,
    mean: Vec<f64>,
    m2: Vec<f64>,
}

impl Moments {
    /// No observations of `len` flows.
    pub(crate) fn new(len: usize) -> Self {
        Self {
            n: 0,
            mean: vec![0.0; len],
            m2: vec![0.0; len],
        }
    }

    /// Adds an observation (Welford's update).
    pub(crate) fn add(&mut self, x: &[f64]) {
        self.n += 1;
        let n = f64::from(self.n);
        for ((m, m2), &x) in self.mean.iter_mut().zip(&mut self.m2).zip(x) {
            let d = x - *m;
            *m += d / n;
            *m2 += d * (x - *m);
        }
    }

    /// The sample variance of flow `k`.
    fn var(&self, k: usize) -> f64 {
        self.m2[k] / f64::from(self.n - 1)
    }
}

/// Adds to `out` the flows of a step from `y0` (its degrees tracked) to `y1`:
/// the change of each of the first `n_formation_flows` statistics of
/// `formation` from y0 to y0 | y1, then of each of the first
/// `n_dissolution_flows` of `dissolution` from y0 & y1 to y0 (the statistics
/// after them are blocks).
pub(crate) fn add_flows(
    (formation, n_formation_flows): (&Model, usize),
    (dissolution, n_dissolution_flows): (&Model, usize),
    attributes: &Attributes,
    y0: &Network,
    y1: &Network,
    out: &mut [f64],
) {
    let start = y0.degrees().expect("y0's degrees are tracked");
    let mut degrees = start.to_vec();
    let mut row = vec![0.0; formation.len()];
    for &d in y1.edges().iter().filter(|&&d| !y0.contains(d)) {
        formation.add_change(
            &NetworkView {
                degrees: &degrees,
                attributes,
            },
            d,
            false,
            &mut row,
        );
        degrees[d.low() as usize] += 1;
        degrees[d.high() as usize] += 1;
    }
    for (o, x) in out.iter_mut().zip(&row[..n_formation_flows]) {
        *o += x;
    }
    degrees.copy_from_slice(start);
    let mut row = vec![0.0; dissolution.len()];
    for &d in y0.edges().iter().filter(|&&d| !y1.contains(d)) {
        dissolution.add_change(
            &NetworkView {
                degrees: &degrees,
                attributes,
            },
            d,
            true,
            &mut row,
        );
        degrees[d.low() as usize] -= 1;
        degrees[d.high() as usize] -= 1;
    }
    for (o, x) in out[n_formation_flows..]
        .iter_mut()
        .zip(&row[..n_dissolution_flows])
    {
        *o += x;
    }
}
