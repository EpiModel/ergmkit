## EpiModel: a drop-in for its per-network simulation (`simulate_dat()`), so
## that its `resim_nets()` only needs to call `ergmkit::simulate_dat()`
## instead; and `resim_nets()` itself, for `control.net(resim_nets.FUN = )`.
##
## The first call for a network compiles its formation and dissolution models
## into specs, from the attributes at that time, and keeps them in
## `dat$run$ergmkit` (plain lists: they survive saving and restarts). A
## network the engine cannot simulate the way tergm would (a term or
## constraint it lacks, networkDynamic mode, duration tracking, another
## proposal, a directed or bipartite network) is simulated by
## `EpiModel::simulate_dat()`, with a message naming the reason.

#' Simulate one network of an EpiModel model with ergmkit
#'
#' A drop-in for `EpiModel::simulate_dat()` in tergmLite mode, with the same
#' arguments and result: the network's edgelist (`dat$run$el[[network]]`)
#' after `nsteps` time steps of `~ Form(formation) + Persist(dissolution)`
#' with the fit's coefficients (`coef.form` after the edges correction, and
#' `coef.diss$coef.adj`), or of the formation model alone with
#' `discordance_fraction = 0` for a duration of 1. tergm's controls
#' (`set.control.tergm`) give the number of proposals.
#'
#' @param dat The `netsim_dat` object.
#' @param at The current time step.
#' @param network The network's index.
#' @param nsteps The number of time steps.
#' @return `dat`, with the network updated.
#' @export
simulate_dat <- function(dat, at, network = 1L, nsteps = 1L) {
  cfg <- if (length(dat$run$ergmkit) >= network) dat$run$ergmkit[[network]]
  if (is.null(cfg)) {
    cfg <- epimodel_config(dat, network)
    if (is.null(dat$run$ergmkit)) dat$run$ergmkit <- list()
    dat$run$ergmkit[[network]] <- cfg
  }
  if (!cfg$ok) return(EpiModel::simulate_dat(dat, at, network, nsteps))
  nwparam <- EpiModel::get_nwparam(dat, network = network)
  el <- dat$run$el[[network]]
  attrs <- EpiModel::get_attr_list(dat, cfg$attrs)
  coef_form <- numeric(length(cfg$form$names))
  coef_form[cfg$form_index] <- nwparam$coef.form
  coef_pers <- NULL
  if (!is.null(cfg$pers)) {
    coef_pers <- numeric(length(cfg$pers$names))
    coef_pers[cfg$pers_index] <- nwparam$coef.diss$coef.adj
  }
  new <- simulate_stergm(el, attr(el, "n"), cfg$form, cfg$pers, coef_form, coef_pers, attrs, cfg$control, nsteps)
  a <- attributes(el)
  a$dim <- dim(new)
  a$dimnames <- NULL
  attributes(new) <- a
  dat$run$el[[network]] <- new
  dat
}

#' Resimulate the networks of an EpiModel model with ergmkit
#'
#' `EpiModel::resim_nets()` (EpiModel 2.7.0) with [simulate_dat()] in place of
#' `EpiModel::simulate_dat()`, for `control.net(resim_nets.FUN = ergmkit::resim_nets)`:
#' the edges correction, the `dat.updates` hooks and the cumulative edgelist
#' are EpiModel's.
#'
#' @param dat The `netsim_dat` object.
#' @param at The current time step.
#' @return `dat`, with the networks updated.
#' @export
resim_nets <- function(dat, at) {
  active <- EpiModel::get_attr(dat, "active")
  ids_active <- which(active == 1)
  any_active <- length(ids_active) > 0
  if (dat$param$groups == 2) {
    group <- EpiModel::get_attr(dat, "group")
    any_active <- length(intersect(which(group == 1), ids_active)) > 0 &&
      length(intersect(which(group == 2), ids_active)) > 0
  }
  if (any_active && isTRUE(EpiModel::get_control(dat, "resimulate.network"))) {
    dat <- EpiModel::edges_correct(dat, at)
    dat <- utils::getFromNamespace("update_sim_num", "EpiModel")(dat)
    dat_updates <- EpiModel::get_control(dat, "dat.updates") %||% function(dat, ...) dat
    dat <- dat_updates(dat = dat, at = at, network = 0L)
    for (network in seq_len(dat$num.nw)) {
      dat <- simulate_dat(dat = dat, at = at, network = network)
      dat <- dat_updates(dat = dat, at = at, network = network)
    }
  }
  truncate <- EpiModel::get_control(dat, "truncate.el.cuml")
  for (network in seq_len(dat$num.nw)) {
    dat <- EpiModel::update_cumulative_edgelist(dat, network, truncate)
  }
  dat
}

#' The ergmkit configuration of a network: its specs, coefficient positions,
#' attributes and control; or `ok = FALSE` with the reason, after a message
#' @noRd
epimodel_config <- function(dat, network) {
  fallback <- function(why) {
    message("ergmkit: network ", network, " is simulated by tergm (", why, ")")
    list(ok = FALSE, why = why)
  }
  if (!isTRUE(EpiModel::get_control(dat, "tergmLite"))) return(fallback("networkDynamic mode"))
  if (isTRUE(EpiModel::get_network_control(dat, network, "tergmLite.track.duration"))) {
    return(fallback("tergmLite.track.duration"))
  }
  el <- dat$run$el[[network]]
  if (isTRUE(attr(el, "directed")) || isTRUE(as.numeric(attr(el, "bipartite")) > 0)) {
    return(fallback("directed or bipartite network"))
  }
  nwparam <- EpiModel::get_nwparam(dat, network = network)
  if (!is_no_constraint(nwparam$constraints)) return(fallback(paste("constraints", deparse1(nwparam$constraints))))
  ctl <- EpiModel::get_network_control(dat, network, "set.control.tergm")
  prop <- ctl[["MCMC.prop"]]
  if (!is.null(prop) && !identical(deparse1(prop[[length(prop)]]), "discord + sparse")) {
    return(fallback(paste("proposal", deparse1(prop))))
  }
  duration <- nwparam$coef.diss$duration[1]
  tryCatch({
    attrs <- EpiModel::get_attr_list(dat)
    form <- ergm_spec(nwparam$formation, attrs)
    pers <- if (duration > 1) ergm_spec(nwparam$coef.diss$dissolution, attrs)
    used <- unique(unlist(lapply(c(form$spec$attributes, pers$spec$attributes), `[[`, "name")))
    list(ok = TRUE, form = form, pers = pers, attrs = used,
         form_index = coef_index(form, nwparam$coef.form),
         pers_index = if (!is.null(pers)) coef_index(pers, nwparam$coef.diss$coef.adj),
         control = as_stergm_control(ctl, if (duration > 1) ctl[["MCMC.prop.args"]][["discordance_fraction"]] %||% 0.5
                                          else 0))
  }, error = function(e) fallback(conditionMessage(e)))
}

#' A constraints formula that constrains nothing: NULL, `~.` or `~ .`
#' @noRd
is_no_constraint <- function(constraints) {
  if (is.null(constraints)) return(TRUE)
  rhs <- constraints[[length(constraints)]]
  identical(rhs, as.name("."))
}
