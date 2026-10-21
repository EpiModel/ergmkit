## Simulation on edgelists. Thin wrappers: inputs are checked once, by the
## Rust side's constructors (their errors become R errors), and nothing is
## kept between calls. Random numbers come from the engine's own generator,
## seeded from R's (`set.seed()` makes a run reproducible) unless `seed` is
## given.

#' Control of the STERGM time step
#'
#' tergm's adaptive number of Metropolis-Hastings proposals per step
#' (`MCMC.burnin.*` of `tergm::control.simulate.formula.tergm()`) and the
#' discordTNT proposal's discordance fraction. `as_stergm_control()` takes
#' them from a tergm control list.
#'
#' @param min_steps,max_steps,pval,add `MCMC.burnin.min`, `MCMC.burnin.max`,
#'   `MCMC.burnin.pval` and `MCMC.burnin.add`; tergm's defaults.
#' @param discordance_fraction The probability that a proposal is drawn among
#'   the dyads toggled during the step (tergm's 0.5; 0 for duration-1
#'   networks, as EpiModel does). For `as_stergm_control()`, `NULL` takes it
#'   from `ctl$MCMC.prop.args` (0.5 if not set).
#' @param ctl A `control.simulate.formula.tergm()` list.
#' @return A control vector for [simulate_stergm()].
#' @export
stergm_control <- function(min_steps = 1000, max_steps = 1e5, pval = 0.5, add = 1, discordance_fraction = 0.5) {
  c(min_steps = min_steps, max_steps = max_steps, pval = pval, add = add,
    discordance_fraction = discordance_fraction)
}

#' @rdname stergm_control
#' @export
as_stergm_control <- function(ctl, discordance_fraction = NULL) {
  df <- discordance_fraction %||% ctl[["MCMC.prop.args"]][["discordance_fraction"]] %||% 0.5
  stergm_control(ctl[["MCMC.burnin.min"]], ctl[["MCMC.burnin.max"]], ctl[["MCMC.burnin.pval"]],
                 ctl[["MCMC.burnin.add"]], df)
}

#' STERGM time steps
#'
#' tergm's time step (`simulate(..., dynamic = TRUE)` on
#' `~ Form(formation) + Persist(persistence)`): discordTNT proposals and
#' tergm's adaptive number of them, by the Rust engine. With no persistence
#' model, the step simulates the formation model alone from the current
#' network, as EpiModel does for duration-1 networks (with
#' `discordance_fraction = 0`).
#'
#' @param el The current edges: a two-column matrix of node ids (1-based), or
#'   `NULL` for none.
#' @param n The number of nodes.
#' @param formation,persistence `ergmkit_spec`s ([ergm_spec()]); `persistence`
#'   `NULL` for none.
#' @param coef_form,coef_pers Their coefficients, one per statistic
#'   ([spec_coefs()]); -Inf for structural zeros.
#' @param attrs The nodes' attributes, a named list with those of both specs.
#' @param control [stergm_control()].
#' @param nsteps The number of time steps.
#' @param seed `NULL` to seed the engine from R's generator, or a number.
#' @return The edges after the steps, a sorted two-column matrix, with the
#'   number of MH proposals of each step as attribute `n_mh`.
#' @export
simulate_stergm <- function(el, n, formation, persistence = NULL, coef_form, coef_pers = NULL, attrs,
                            control = stergm_control(), nsteps = 1L, seed = NULL) {
  el <- el %||% matrix(0L, 0, 2)
  out <- .Call(wrap__rs_stergm, as.integer(n), as.integer(el[, 1]), as.integer(el[, 2]),
               formation$json, as.numeric(coef_form), encode_attrs(formation, attrs),
               if (is.null(persistence)) "" else persistence$json, as.numeric(coef_pers %||% numeric()),
               if (is.null(persistence)) list() else encode_attrs(persistence, attrs),
               as.numeric(control), as.integer(nsteps), engine_seed(seed))
  structure(cbind(out$tails, out$heads), n_mh = out$n_mh)
}

#' Exact draws from a dyad-independent ERGM
#'
#' Every dyad is an edge independently, with its probability under the model.
#' By Poisson thinning (EpiModelHIV-p's `simulate_dyadindep()` method), which
#' handles numeric attributes, or by node types, which needs categorical ones.
#'
#' @param n The number of nodes.
#' @param spec An `ergmkit_spec` of dyad-independent terms.
#' @param coef Its coefficients, one per statistic ([spec_coefs()]).
#' @param attrs The nodes' attributes, a named list.
#' @param method `"thinning"` or `"types"`.
#' @param seed `NULL` to seed the engine from R's generator, or a number.
#' @return The edges, a sorted two-column matrix.
#' @export
simulate_exact <- function(n, spec, coef, attrs, method = c("thinning", "types"), seed = NULL) {
  out <- .Call(wrap__rs_draw, as.integer(n), spec$json, as.numeric(coef), encode_attrs(spec, attrs),
               match.arg(method), engine_seed(seed))
  cbind(out$tails, out$heads)
}

#' Change statistics
#'
#' For each dyad, the spec's statistics with the dyad as an edge minus
#' without it, on the network of `el`: what the engine's sampler uses, to
#' check against ergm.
#'
#' @inheritParams simulate_stergm
#' @param spec An `ergmkit_spec`.
#' @param dyads A two-column matrix of node pairs.
#' @return A matrix, one row per dyad and one column per statistic.
#' @export
change_stats <- function(spec, attrs, el, n, dyads) {
  el <- el %||% matrix(0L, 0, 2)
  x <- .Call(wrap__rs_change_stats, as.integer(n), as.integer(el[, 1]), as.integer(el[, 2]), spec$json,
             encode_attrs(spec, attrs), as.integer(dyads[, 1]), as.integer(dyads[, 2]))
  matrix(x, nrow = nrow(dyads), dimnames = list(NULL, spec$names))
}

#' The attributes of a spec, in its order: 0-based codes into the levels of a
#' categorical attribute (NA for a value outside them, an error on the Rust
#' side), values of a numeric one
#' @noRd
encode_attrs <- function(spec, attrs) {
  lapply(spec$spec$attributes, function(a) {
    x <- attrs[[a$name]]
    if (isTRUE(a$numeric)) return(as.numeric(x))
    v <- spec$values[[a$name]]
    if (is.character(v) && !is.character(x)) x <- as.character(x)
    match(x, v) - 1L
  })
}

#' Two numbers from R's generator, or the seed given
#' @noRd
engine_seed <- function(seed) as.numeric(seed %||% sample.int(.Machine$integer.max, 2L))
