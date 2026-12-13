//! Math functions the standard library lacks, and the arithmetic of the linear
//! predictor shared by the samplers.
//!
//! The crate's math is std's (`exp`, `ln`, `ln_1p`, `powf`), which calls the
//! platform's math library: chains may differ in their last bits from one
//! platform to another, and only their distributions are promised there. The
//! `libm` crate is used only for `erfc`, because std has no stable version of
//! it, as its own README advises (depend on it for what std lacks).

/// Pr(Z > z) for a standard normal Z.
///
/// `erfc` has no stable version in std; it comes from the `libm` crate (a
/// Rust port of musl's libm). The stopping rule's decisions can depend on its
/// last bit near the threshold, so the recorded digests
/// (`src/tests/golden.rs`) assume this implementation.
pub(crate) fn normal_upper_tail(z: f64) -> f64 {
    0.5 * libm::erfc(z / std::f64::consts::SQRT_2)
}

/// The quantile is searched in [-40, 40]: beyond 40, the tail underflows to
/// 0 (and to 1 below -40), so every `p` in (0, 1) has its z inside.
const QUANTILE_BRACKET: f64 = 40.0;

/// Bisection steps of the quantile: each halves the bracket, which is down
/// to two adjacent doubles well before 200.
const BISECTION_STEPS: u32 = 200;

/// The z with Pr(Z > z) = `p` for a standard normal Z, `p` in (0, 1), by
/// bisection on [`normal_upper_tail`].
pub(crate) fn normal_upper_quantile(p: f64) -> f64 {
    let (mut lo, mut hi) = (-QUANTILE_BRACKET, QUANTILE_BRACKET);
    for _ in 0..BISECTION_STEPS {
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
/// coefficients `theta`: -Inf if a -Inf coefficient's statistic changes.
/// Only the products of a nonzero change and a nonzero coefficient are added,
/// in statistic order: the others (+0 or -0) would not change a bit of the
/// sum, and a zero coefficient times an overflowed change would be NaN.
pub(crate) fn eta_from(start: f64, changes: &[f64], theta: &[f64]) -> f64 {
    let mut eta = start;
    for (&c, &t) in changes.iter().zip(theta) {
        if c != 0.0 && t != 0.0 {
            if t == f64::NEG_INFINITY {
                return f64::NEG_INFINITY;
            }
            eta += t * c;
        }
    }
    eta
}

/// The probability of an edge of linear predictor `eta`, logistic(eta).
pub(crate) fn logistic(eta: f64) -> f64 {
    if eta >= 0.0 {
        1.0 / (1.0 + (-eta).exp())
    } else {
        let e = eta.exp();
        e / (1.0 + e)
    }
}

/// Above this eta, ln(1 + exp(eta)) is eta in double precision: the
/// difference, about exp(-eta), is below 1e-15, less than half the spacing of
/// the doubles there.
const LOG1P_EXP_IDENTITY_ABOVE: f64 = 35.0;

/// ln(1 + exp(eta)): the hazard of a dyad, whose edge probability is
/// 1 - exp(-hazard) = logistic(eta). 0 at -Inf, `eta` itself above 35.
pub(crate) fn log1p_exp(eta: f64) -> f64 {
    if eta == f64::NEG_INFINITY {
        0.0
    } else if eta > LOG1P_EXP_IDENTITY_ABOVE {
        eta
    } else {
        eta.exp().ln_1p()
    }
}
