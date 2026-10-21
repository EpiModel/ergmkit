#' ergmkit: simulation of ERGMs and STERGMs with the Rust engine ergmkit
#'
#' The statnet side of the Rust crate ergmkit: ergm formulas and fits become
#' model specs, the language-agnostic description the crate builds its models
#' from ([ergm_spec()], [from_ergm()], [spec_coefs()]). The specs then drive
#' tergm's time step ([simulate_stergm()]) and exact draws from
#' dyad-independent models ([simulate_exact()]), on edgelists, so that any
#' simulator (an EpiModel network step, for one) can call them.
#'
#' @keywords internal
#' @useDynLib ergmkit, .registration = TRUE
"_PACKAGE"

`%||%` <- function(x, y) if (is.null(x)) y else x
