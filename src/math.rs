//! Math functions the standard library lacks, and the arithmetic of the linear
//! predictor shared by the samplers.

#[allow(unsafe_code)]
mod libm {
    unsafe extern "C" {
        /// libm's complementary error function (std links libm on every
        /// platform with a system math library). The stopping rule's decisions
        /// can depend on its last bit near the threshold, so the recorded
        /// chains (`src/tests/golden.rs`) assume this implementation.
        pub safe fn erfc(x: f64) -> f64;
    }
}

/// Pr(Z > z) for a standard normal Z.
pub(crate) fn normal_upper_tail(z: f64) -> f64 {
    0.5 * libm::erfc(z / std::f64::consts::SQRT_2)
}

/// The z with Pr(Z > z) = `p` for a standard normal Z, `p` in (0, 1), by
/// bisection on [`normal_upper_tail`].
pub(crate) fn normal_upper_quantile(p: f64) -> f64 {
    let (mut lo, mut hi) = (-40.0_f64, 40.0_f64);
    for _ in 0..200 {
        let mid = f64::midpoint(lo, hi);
        if normal_upper_tail(mid) > p {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    f64::midpoint(lo, hi)
}

/// `start` plus the linear predictor of change statistics `changes` with
/// coefficients `coefs`: -Inf if a -Inf coefficient's statistic changes.
/// Only the nonzero changes are added, in statistic order: adding the others
/// (+0 or -0) would not change a bit of the sum.
pub(crate) fn log_odds_from(start: f64, changes: &[f64], coefs: &[f64]) -> f64 {
    let mut log_odds = start;
    for (&c, &t) in changes.iter().zip(coefs) {
        if c != 0.0 {
            if t == f64::NEG_INFINITY {
                return f64::NEG_INFINITY;
            }
            log_odds += t * c;
        }
    }
    log_odds
}

/// The probability of an edge of log-odds `log_odds`: logistic(log_odds).
pub(crate) fn logistic(log_odds: f64) -> f64 {
    if log_odds >= 0.0 {
        1.0 / (1.0 + (-log_odds).exp())
    } else {
        let e = log_odds.exp();
        e / (1.0 + e)
    }
}

/// ln(1 + exp(log_odds)): the hazard of a dyad, whose edge probability is
/// 1 - exp(-hazard) = logistic(log_odds). 0 at -Inf, `log_odds` itself above
/// 35.
pub(crate) fn log1p_exp(log_odds: f64) -> f64 {
    if log_odds == f64::NEG_INFINITY {
        0.0
    } else if log_odds > 35.0 {
        log_odds
    } else {
        log_odds.exp().ln_1p()
    }
}
