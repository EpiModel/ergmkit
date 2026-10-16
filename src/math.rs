//! Math functions the standard library lacks.

#[allow(unsafe_code)]
mod libm {
    unsafe extern "C" {
        /// The C library's complementary error function. std links libm on
        /// every platform Rust targets with a C library, and calling the same
        /// function as the C engine keeps the stopping rule's decisions
        /// identical.
        pub safe fn erfc(x: f64) -> f64;
    }
}

/// Pr(Z > z) for a standard normal Z.
pub(crate) fn normal_upper_tail(z: f64) -> f64 {
    0.5 * libm::erfc(z / std::f64::consts::SQRT_2)
}
