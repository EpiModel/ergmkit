//! Math functions the standard library lacks.

#[allow(unsafe_code)]
mod libm {
    unsafe extern "C" {
        /// libm's complementary error function (std links libm on every
        /// platform with a system math library). The stopping rule's decisions
        /// can depend on its last bit near the threshold, so the recorded
        /// chains (`tests/golden.rs`) assume this implementation.
        pub safe fn erfc(x: f64) -> f64;
    }
}

/// Pr(Z > z) for a standard normal Z.
pub(crate) fn normal_upper_tail(z: f64) -> f64 {
    0.5 * libm::erfc(z / std::f64::consts::SQRT_2)
}
