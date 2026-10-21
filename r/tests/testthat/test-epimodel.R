## A small SI model in tergmLite mode, its network resimulated by ergmkit
epimodel_sim <- function(formation, target_stats, resim, nsteps = 20, constraints = NULL) {
  nw <- EpiModel::network_initialize(300)
  nw <- network::set.vertex.attribute(nw, "race", rep(c("B", "W"), 150))
  args <- list(nw, formation, target_stats, EpiModel::dissolution_coefs(~offset(edges), 20), verbose = FALSE)
  if (!is.null(constraints)) args$constraints <- constraints
  est <- do.call(EpiModel::netest, args)
  param <- EpiModel::param.net(inf.prob = 0.3, act.rate = 1)
  init <- EpiModel::init.net(i.num = 10)
  control <- EpiModel::control.net(type = "SI", nsims = 1, nsteps = nsteps, tergmLite = TRUE,
                                   resimulate.network = TRUE,
                                   resim_nets.FUN = resim, save.run = TRUE, verbose = FALSE)
  EpiModel::netsim(est, param, init, control)
}

test_that("resim_nets runs an EpiModel model with ergmkit", {
  skip_if_not_installed("EpiModel")
  set.seed(1)
  sim <- epimodel_sim(~ edges + nodematch("race"), c(150, 100), ergmkit::resim_nets)
  ep <- as.data.frame(sim)
  expect_identical(nrow(ep), 20L)
  expect_true(all(ep$i.num >= 10))
  el <- sim$run[[1]]$el[[1]]
  expect_gt(nrow(el), 100)
  expect_lt(nrow(el), 220)
  expect_identical(attr(el, "n"), 300L)
  expect_s3_class(el, "edgelist")
})

test_that("unsupported networks fall back to tergm, with a message", {
  skip_if_not_installed("EpiModel")
  set.seed(1)
  expect_message(sim <- epimodel_sim(~edges, 150, ergmkit::resim_nets, nsteps = 5, constraints = ~bd(maxout = 2)),
                 "simulated by tergm \\(constraints")
  expect_identical(nrow(as.data.frame(sim)), 5L)
})
