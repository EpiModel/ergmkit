test_that("exact draws are on target, by thinning and by types", {
  x <- test_network(n = 200)
  spec <- ergm_spec(~ edges + nodefactor("race") + nodematch("grp"), x$attrs)
  coef <- c(-5, 0, 0.4, 0.8, 1)
  # the expected number of edges, summed over dyads
  pairs <- t(combn(x$n, 2))
  code <- match(x$attrs$race, c("B", "H", "W"))
  eta <- coef[1] + c(0, 0.4, 0.8)[code[pairs[, 1]]] + c(0, 0.4, 0.8)[code[pairs[, 2]]] +
    coef[5] * (x$attrs$grp[pairs[, 1]] == x$attrs$grp[pairs[, 2]])
  p <- stats::plogis(eta)
  for (method in c("thinning", "types")) {
    set.seed(1)
    edges <- replicate(300, nrow(simulate_exact(x$n, spec, coef, x$attrs, method)))
    z <- (mean(edges) - sum(p)) / sqrt(sum(p * (1 - p)) / length(edges))
    expect_lt(abs(z), 4, label = method)
  }
  el <- simulate_exact(x$n, spec, coef, x$attrs, seed = 5)
  expect_true(all(el[, 1] < el[, 2]))
  expect_false(is.unsorted(el[, 1] * 1e6 + el[, 2]))
})

test_that("numeric attributes need thinning; blocks are never edges", {
  x <- test_network(n = 200)
  spec <- ergm_spec(~ edges + absdiff("age"), x$attrs)
  expect_gt(nrow(simulate_exact(x$n, spec, c(-3, -0.02), x$attrs)), 0)
  expect_error(simulate_exact(x$n, spec, c(-3, -0.02), x$attrs, "types"), "categorical")
  blocked <- ergm_spec(~edges, x$attrs, ~blocks("race", levels2 = TRUE))
  # every pair of levels blocked: no edge at all
  expect_identical(nrow(simulate_exact(x$n, blocked, -1, x$attrs)), 0L)
  within <- ergm_spec(~edges, x$attrs, ~blocks("race", levels2 = c(1, 3, 6)))
  el <- simulate_exact(x$n, within, -2, x$attrs)
  expect_gt(nrow(el), 0)
  expect_true(all(x$attrs$race[el[, 1]] != x$attrs$race[el[, 2]]))
})

test_that("STERGM steps are reproducible and on scale", {
  x <- test_network(n = 500, n_edges = 0)
  form <- ergm_spec(~ edges + nodematch("race") + concurrent, x$attrs)
  pers <- ergm_spec(~edges, x$attrs)
  # formation for mean degree about 0.8 at duration 20 (edges dissolve at 1/20)
  coef_form <- c(log(200 / 20 / choose(500, 2)), 0.5, -0.5)
  run <- function(seed) {
    el <- NULL
    for (t in 1:150) el <- simulate_stergm(el, x$n, form, pers, coef_form, log(19), x$attrs, seed = seed + t)
    el
  }
  a <- run(10)
  expect_identical(a, run(10))
  expect_gt(nrow(a), 100)
  expect_lt(nrow(a), 400)
  set.seed(3)
  b <- simulate_stergm(a, x$n, form, pers, coef_form, log(19), x$attrs, nsteps = 3)
  set.seed(3)
  expect_identical(simulate_stergm(a, x$n, form, pers, coef_form, log(19), x$attrs, nsteps = 3), b)
  expect_length(attr(b, "n_mh"), 3)
  expect_true(all(attr(b, "n_mh") >= 1000))
  # formation alone, from the current network (EpiModel's duration-1 networks)
  one <- simulate_stergm(a, x$n, form, NULL, coef_form, NULL, x$attrs, stergm_control(discordance_fraction = 0))
  expect_true(is.matrix(one))
})

test_that("inputs are checked by the engine", {
  x <- test_network(n = 50, n_edges = 0)
  form <- ergm_spec(~ edges + nodefactor("race"), x$attrs)
  expect_error(simulate_stergm(NULL, x$n, form, NULL, c(-3, 0), NULL, x$attrs), "coefficients")
  expect_error(simulate_stergm(cbind(1, 1), x$n, form, NULL, c(-3, 0, 0, 0), NULL, x$attrs), "edge 1")
  expect_error(simulate_stergm(rbind(c(1, 2), c(2, 1)), x$n, form, NULL, c(-3, 0, 0, 0), NULL, x$attrs), "twice")
  bad <- x$attrs
  bad$race[3] <- "Q"
  expect_error(simulate_stergm(NULL, x$n, form, NULL, c(-3, 0, 0, 0), NULL, bad), "outside its levels")
})

test_that("tergm controls convert", {
  ctl <- list(MCMC.burnin.min = 2000, MCMC.burnin.max = 5e4, MCMC.burnin.pval = 0.2, MCMC.burnin.add = 1,
              MCMC.prop.args = list(discordance_fraction = 0.3))
  expect_identical(unname(as_stergm_control(ctl)), c(2000, 5e4, 0.2, 1, 0.3))
  expect_identical(unname(as_stergm_control(ctl, 0)), c(2000, 5e4, 0.2, 1, 0))
})
