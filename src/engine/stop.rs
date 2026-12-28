//! How many proposals the within-step chain makes.

use crate::Error;
use crate::math::{normal_upper_quantile, normal_upper_tail};
use rand::{Rng, RngExt};
#[cfg(feature = "serde")]
use serde::{Deserialize, Serialize};

/// How many Metropolis-Hastings proposals a time step makes: tergm's chain,
/// and the formation chain of the separable step.
///
/// More rules may come: match with a wildcard arm. As data (the `serde`
/// feature): `{"tergm": {"min_proposals": 1000, ...}}`, `{"per_node": 2.0}`,
/// `{"fixed": 5000}`.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(rename_all = "snake_case")
)]
#[non_exhaustive]
pub enum StopControl {
    /// tergm's adaptive rule ([`TergmControl`]): fewer proposals per node as
    /// the population grows. The rule for parity with tergm.
    Tergm(TergmControl),
    /// A fixed number of proposals per node of the network at the start of
    /// each step, rounded (at least one, and `u32::MAX` at most: a larger
    /// product saturates there): the work grows with the population.
    /// The rule outside parity, with the number from
    /// [`CompiledStergm::calibrate`](crate::CompiledStergm::calibrate).
    PerNode(f64),
    /// A fixed number of proposals per step (at least one): tests,
    /// benchmarks, a population that does not change.
    Fixed(u32),
}

impl Default for StopControl {
    /// tergm's rule with tergm's defaults.
    fn default() -> Self {
        Self::Tergm(TergmControl::default())
    }
}

impl From<TergmControl> for StopControl {
    fn from(control: TergmControl) -> Self {
        Self::Tergm(control)
    }
}

/// The state of a [`StopControl`] during a step: decides when the chain ends.
#[derive(Clone, Debug)]
pub(crate) enum Stop {
    /// tergm's adaptive rule.
    Tergm(TergmStop),
    /// A number of proposals fixed at the start of each step: per node, or
    /// per step.
    Count {
        per_node: Option<f64>,
        proposals: u32,
    },
}

impl Stop {
    /// The rule of `control`.
    ///
    /// # Errors
    ///
    /// As [`TergmStop::new`]; or proposals per node not finite and positive,
    /// or a fixed number of 0.
    pub(crate) fn new(control: StopControl) -> Result<Self, Error> {
        Ok(match control {
            StopControl::Tergm(c) => Self::Tergm(TergmStop::new(c)?),
            StopControl::PerNode(k) => {
                if !(k.is_finite() && k > 0.0) {
                    return Err(Error::InvalidControl(
                        "proposals per node must be finite and positive",
                    ));
                }
                Self::Count {
                    per_node: Some(k),
                    // a placeholder: `start` sets it from the step's nodes
                    proposals: 1,
                }
            }
            StopControl::Fixed(proposals) => {
                if proposals == 0 {
                    return Err(Error::InvalidControl(
                        "a fixed number of proposals must be at least 1",
                    ));
                }
                Self::Count {
                    per_node: None,
                    proposals,
                }
            }
        })
    }

    /// Called before the first proposal of a step, on a network of `n_nodes`
    /// nodes. A count per node saturates at `u32::MAX` proposals.
    pub(crate) fn start(&mut self, n_nodes: u32) {
        match self {
            Self::Tergm(s) => s.start(),
            Self::Count {
                per_node: Some(k),
                proposals,
            } => {
                *proposals = proposals_of(*k, n_nodes);
            }
            Self::Count { per_node: None, .. } => {}
        }
    }

    /// Called after proposal number `proposal` (from 0), which changed the
    /// discord size (dyads toggled an odd number of times) by `increment`.
    /// True to end the step after it.
    #[inline]
    pub(crate) fn after(
        &mut self,
        proposal: u32,
        increment: f64,
        rng: &mut (impl Rng + ?Sized),
    ) -> bool {
        match self {
            Self::Tergm(s) => s.after(proposal, increment, rng),
            Self::Count { proposals, .. } => proposal + 1 >= *proposals,
        }
    }
}

/// The proposals of a step at `per_node` on `n_nodes` nodes: at least 1, and
/// at most `u32::MAX`.
pub(crate) fn proposals_of(per_node: f64, n_nodes: u32) -> u32 {
    ((per_node * f64::from(n_nodes)).round() as u32).max(1)
}

/// tergm's `control.simulate.formula.tergm()` settings of the stopping rule.
#[derive(Clone, Copy, Debug, PartialEq)]
#[cfg_attr(
    feature = "serde",
    derive(Serialize, Deserialize),
    serde(default, deny_unknown_fields)
)]
pub struct TergmControl {
    /// `MCMC.burnin.min`: the test starts after this many proposals; it also
    /// sets the decay.
    pub min_proposals: u32,
    /// `MCMC.burnin.max`: the most proposals of a step.
    pub max_proposals: u32,
    /// `MCMC.burnin.pval`.
    pub pval: f64,
    /// `MCMC.burnin.add`: after the test passes at proposal s, about s * add
    /// more.
    pub add: f64,
}

impl Default for TergmControl {
    /// tergm's defaults (`control.simulate.formula.tergm()`).
    fn default() -> Self {
        Self {
            min_proposals: 1000,
            max_proposals: 100_000,
            pval: 0.5,
            add: 1.0,
        }
    }
}

/// tergm's adaptive rule (`MCMCDyn1Step`): an exponentially weighted mean of
/// the per-proposal change in the discord size, tested for being positive
/// (still growing); once Pr(Z > z) > pval, `add` times as many proposals
/// again, then stop.
///
/// The test's mean and its standard error come from four decayed sums,
/// named as tergm names them: `si` and `si2`, the weighted sums of the
/// increments and of their squares; `sw` and `sw2`, the sums of the weights
/// and of their squares, each weight multiplied by `decay` at each proposal.
#[derive(Clone, Debug)]
pub(crate) struct TergmStop {
    control: TergmControl,
    decay: f64,
    critical_z: f64,
    si: f64,
    si2: f64,
    sw: f64,
    sw2: f64,
    finished: u32,
    extra_proposals: u32,
}

impl TergmStop {
    /// How close to `critical_z` a z is compared through the tail itself rather
    /// than with `critical_z`: far above the bisection's error on `critical_z`.
    const CRITICAL_Z_MARGIN: f64 = 1e-6;

    /// The rule with `control`.
    ///
    /// # Errors
    ///
    /// Unless 1 <= `min_proposals` <= `max_proposals`, `pval` is in (0, 1) and `add`
    /// is at least 0.
    pub(crate) fn new(control: TergmControl) -> Result<Self, Error> {
        if control.min_proposals < 1 || control.max_proposals < control.min_proposals {
            return Err(Error::InvalidControl(
                "need 1 <= min_proposals <= max_proposals",
            ));
        }
        if control.pval.is_nan() || control.pval <= 0.0 || control.pval >= 1.0 {
            return Err(Error::InvalidControl("pval must be in (0, 1)"));
        }
        if control.add.is_nan() || control.add < 0.0 {
            return Err(Error::InvalidControl("add must be >= 0"));
        }
        // Pr(Z > z) > pval <=> z < critical_z, with critical_z found once by
        // bisection; the tail itself only near critical_z, so that the
        // decisions are reproducible bit for bit
        let critical_z = normal_upper_quantile(control.pval);
        Ok(Self {
            control,
            decay: 1.0 - 1.0 / f64::from(control.min_proposals),
            critical_z,
            si: 0.0,
            si2: 0.0,
            sw: 0.0,
            sw2: 0.0,
            finished: 0,
            extra_proposals: 0,
        })
    }

    fn start(&mut self) {
        self.si = 0.0;
        self.si2 = 0.0;
        self.sw = 0.0;
        self.sw2 = 0.0;
        self.finished = 0;
        self.extra_proposals = 0;
    }

    fn after(&mut self, proposal: u32, increment: f64, rng: &mut (impl Rng + ?Sized)) -> bool {
        let d = self.decay;
        self.sw *= d;
        self.si *= d;
        self.sw += 1.0;
        self.si += increment;
        self.sw2 *= d * d;
        self.si2 *= d;
        self.sw2 += 1.0;
        self.si2 += increment * increment;

        if proposal >= self.control.min_proposals && self.finished == 0 {
            let z = self.z();
            // NaN (0 / 0) never passes: it takes the `else` branch, where
            // the tail of NaN is NaN, above no pval
            let pass = if (z - self.critical_z).abs() > Self::CRITICAL_Z_MARGIN {
                z < self.critical_z
            } else {
                normal_upper_tail(z) > self.control.pval
            };
            if pass {
                self.extra_proposals = (f64::from(proposal) * self.control.add
                    + f64::from(u8::from(rng.random::<bool>())))
                    as u32;
                self.finished += 1;
            }
        }
        if self.finished > 0 {
            self.finished += 1;
        }
        proposal + 1 >= self.control.max_proposals || self.finished > self.extra_proposals
    }

    /// The mean increment over its standard error, from the decayed sums.
    fn z(&self) -> f64 {
        let mi = self.si / self.sw;
        let vi = self.si2 / self.sw - mi * mi;
        mi / (vi * self.sw2 / (self.sw * self.sw)).sqrt()
    }
}
