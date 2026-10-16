//! When the within-step chain stops.

use crate::math::normal_upper_tail;
use crate::{Error, Rng};

/// Decides when the within-step chain of a time step ends.
pub trait StopRule {
    /// Called before the first proposal of a step.
    fn start(&mut self);

    /// Called after proposal `step` (0-based), which changed the discord size
    /// (dyads toggled an odd number of times) by `increment`. True to end the
    /// step after it.
    fn after(&mut self, step: u32, increment: f64, rng: &mut Rng) -> bool;

    /// The rule's current statistic, for diagnostics (NaN if none).
    fn statistic(&self) -> f64 {
        f64::NAN
    }

    /// The proposal at which the rule decided to stop (1-based), if it did
    /// before its cap.
    fn decided_at(&self) -> Option<u32> {
        None
    }
}

/// A fixed number of proposals per step.
#[derive(Clone, Copy, Debug)]
pub struct FixedSteps(pub u32);

impl StopRule for FixedSteps {
    fn start(&mut self) {}

    fn after(&mut self, step: u32, _: f64, _: &mut Rng) -> bool {
        step + 1 >= self.0
    }
}

/// tergm's `control.simulate.formula.tergm()` settings of the stopping rule.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TergmControl {
    /// `MCMC.burnin.min`: the test starts here; it also sets the decay.
    pub min_steps: u32,
    /// `MCMC.burnin.max`: the cap.
    pub max_steps: u32,
    /// `MCMC.burnin.pval`.
    pub pval: f64,
    /// `MCMC.burnin.add`: after the test passes at step s, about s * add more.
    pub add: f64,
}

impl Default for TergmControl {
    /// EpiModelHIV-p's `control_msm()` (tergm's defaults, but `MCMC.burnin.min`).
    fn default() -> Self {
        Self { min_steps: 5000, max_steps: 100_000, pval: 0.2, add: 1.0 }
    }
}

/// tergm's adaptive rule (`MCMCDyn1Step`): an exponentially weighted mean of
/// the per-proposal change in the discord size, tested for being positive
/// (still growing); once Pr(Z > z) > pval, `add` times as many proposals
/// again, then stop.
#[derive(Clone, Debug)]
pub struct TergmStop {
    control: TergmControl,
    decay: f64,
    z_crit: f64,
    si: f64,
    si2: f64,
    sw: f64,
    sw2: f64,
    finished: u32,
    extra_steps: u32,
    passed_at: Option<u32>,
}

impl TergmStop {
    /// The rule with `control`.
    ///
    /// # Errors
    ///
    /// Unless 1 <= `min_steps` <= `max_steps`, `pval` is in (0, 1) and `add`
    /// is at least 0.
    pub fn new(control: TergmControl) -> Result<Self, Error> {
        if control.min_steps < 1 || control.max_steps < control.min_steps {
            return Err(Error::InvalidControl("need 1 <= min_steps <= max_steps"));
        }
        if control.pval.is_nan() || control.pval <= 0.0 || control.pval >= 1.0 {
            return Err(Error::InvalidControl("pval must be in (0, 1)"));
        }
        if control.add.is_nan() || control.add < 0.0 {
            return Err(Error::InvalidControl("add must be >= 0"));
        }
        // Pr(Z > z) > pval <=> z < z_crit, with z_crit found once by
        // bisection; the tail itself only near z_crit, so that the decisions
        // are the C engine's bit for bit
        let (mut lo, mut hi) = (-40.0_f64, 40.0_f64);
        for _ in 0..200 {
            let mid = 0.5 * (lo + hi);
            if normal_upper_tail(mid) > control.pval {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        Ok(Self {
            control,
            decay: 1.0 - 1.0 / f64::from(control.min_steps),
            z_crit: 0.5 * (lo + hi),
            si: 0.0,
            si2: 0.0,
            sw: 0.0,
            sw2: 0.0,
            finished: 0,
            extra_steps: 0,
            passed_at: None,
        })
    }

    /// The settings.
    pub fn control(&self) -> TergmControl {
        self.control
    }
}

impl StopRule for TergmStop {
    fn start(&mut self) {
        self.si = 0.0;
        self.si2 = 0.0;
        self.sw = 0.0;
        self.sw2 = 0.0;
        self.finished = 0;
        self.extra_steps = 0;
        self.passed_at = None;
    }

    fn after(&mut self, step: u32, increment: f64, rng: &mut Rng) -> bool {
        let d = self.decay;
        self.sw *= d;
        self.si *= d;
        self.sw += 1.0;
        self.si += increment;
        self.sw2 *= d * d;
        self.si2 *= d;
        self.sw2 += 1.0;
        self.si2 += increment * increment;

        if step >= self.control.min_steps && self.finished == 0 {
            let z = self.statistic();
            // NaN (0 / 0) never passes
            let pass = if (z - self.z_crit).abs() > 1e-6 {
                z < self.z_crit
            } else {
                normal_upper_tail(z) > self.control.pval
            };
            if pass {
                self.extra_steps = (f64::from(step) * self.control.add + rng.unif().round()) as u32;
                self.finished += 1;
                self.passed_at = Some(step + 1);
            }
        }
        if self.finished > 0 {
            self.finished += 1;
        }
        step + 1 >= self.control.max_steps || self.finished > self.extra_steps
    }

    /// The mean increment over its standard error, from the decayed sums.
    fn statistic(&self) -> f64 {
        let mi = self.si / self.sw;
        let vi = self.si2 / self.sw - mi * mi;
        mi / (vi * self.sw2 / (self.sw * self.sw)).sqrt()
    }

    fn decided_at(&self) -> Option<u32> {
        self.passed_at
    }
}
