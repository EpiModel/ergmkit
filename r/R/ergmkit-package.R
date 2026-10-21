#' ergmkit: simulation of ERGMs and STERGMs with the Rust engine ergmkit
#'
#' ergm formulas and fits become model specs, the language-agnostic
#' description the Rust crate ergmkit builds its models from
#' ([ergm_spec()], [from_netest()], [from_ergm()], [spec_coefs()]). The specs
#' then drive tergm's time step ([simulate_stergm()]) and exact draws from
#' dyad-independent models ([simulate_exact()]), on edgelists. For EpiModel,
#' [simulate_dat()] is a drop-in for `EpiModel::simulate_dat()`, and
#' [resim_nets()] for `EpiModel::resim_nets()`.
#'
#' @keywords internal
#' @useDynLib ergmkit, .registration = TRUE
"_PACKAGE"

`%||%` <- function(x, y) if (is.null(x)) y else x
