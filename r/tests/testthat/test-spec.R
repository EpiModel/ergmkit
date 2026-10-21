## The formula and full-levels ergm formula of each term: the spec's names and
## change statistics must be ergm's for the full-levels formula
term_cases <- list(
  list(~edges, ~edges),
  list(~nodematch("race"), ~nodematch("race")),
  list(~nodematch("race", diff = TRUE), ~nodematch("race", diff = TRUE, levels = TRUE)),
  list(~nodematch("grp", levels = c(2, 4)), ~nodematch("grp", levels = c(2, 4))),
  list(~nodematch("grp", levels = I(c(3, 4))), ~nodematch("grp", levels = I(c(3, 4)))),
  list(~nodefactor("race"), ~nodefactor("race", levels = TRUE)),
  list(~nodefactor("grp", levels = -2), ~nodefactor("grp", levels = TRUE)),
  list(~nodemix("race"), ~nodemix("race", levels2 = TRUE)),
  list(~nodecov("age"), ~nodecov("age")),
  list(~absdiff("age"), ~absdiff("age")),
  list(~absdiff("age", pow = 2), ~absdiff("age", pow = 2)),
  list(~absdiff("age", pow = 0.5), ~absdiff("age", pow = 0.5)),
  list(~concurrent, ~concurrent),
  list(~degrange(from = 3), ~degrange(from = 3)),
  list(~isolates, ~isolates),
  list(~offset(nodematch(~race, diff = TRUE)), ~nodematch("race", diff = TRUE, levels = TRUE))
)

test_that("names and change statistics are ergm's", {
  skip_if_not_installed("ergm")
  x <- test_network()
  nw <- as_network(x)
  set.seed(2)
  dyads <- rbind(t(replicate(40, sort(sample(x$n, 2)))), x$el[1:10, ])
  key <- function(m) paste(m[, 1], m[, 2])
  for (case in term_cases) {
    spec <- ergm_spec(case[[1]], nw)
    s0 <- ergm_stats(case[[2]], x, x$el)
    expect_identical(spec$names, names(s0), label = deparse1(case[[1]]))
    expected <- t(vapply(seq_len(nrow(dyads)), function(k) {
      d <- dyads[k, , drop = FALSE]
      on <- key(x$el) == key(d)
      if (any(on)) s0 - ergm_stats(case[[2]], x, x$el[!on, , drop = FALSE]) else ergm_stats(case[[2]], x, rbind(x$el, d)) - s0
    }, s0))
    if (length(s0) == 1) expected <- t(expected)
    got <- change_stats(spec, x$attrs, x$el, x$n, dyads)
    expect_equal(unname(got), unname(expected), label = deparse1(case[[1]]))
  }
})

test_that("a formula of several terms keeps their order and the attributes' levels", {
  x <- test_network()
  spec <- ergm_spec(~ edges + nodefactor("race") + offset(nodematch("grp", diff = TRUE)) + absdiff("age"), x$attrs)
  expect_s3_class(spec, "ergmkit_spec")
  expect_identical(spec$names, c("edges", paste0("nodefactor.race.", c("B", "H", "W")),
                                 paste0("nodematch.grp.", 1:4), "absdiff.age"))
  expect_identical(spec$values$race, c("B", "H", "W"))
  expect_identical(spec$values$grp, 1:4)
  expect_output(print(spec), "4 terms, 9 statistics")
})

test_that("coefficients map by name, dropped levels at 0", {
  x <- test_network()
  spec <- ergm_spec(~ edges + nodefactor("race") + nodematch("grp", diff = TRUE), x$attrs)
  coef <- c(edges = -4, nodefactor.race.H = 0.2, nodefactor.race.W = 0.3, `offset(nodematch.grp.2)` = -Inf)
  full <- spec_coefs(spec, coef)
  expect_identical(names(full), spec$names)
  expect_identical(unname(full), c(-4, 0, 0.2, 0.3, 0, -Inf, 0, 0))
  expect_identical(unname(spec_coefs(spec, seq_along(spec$names))), as.numeric(seq_along(spec$names)))
  expect_error(spec_coefs(spec, c(nodefactor.race.Q = 1)), "matches no statistic")
  expect_error(spec_coefs(spec, 1:3), "unnamed")
})

test_that("ergm fits map onto specs", {
  skip_if_not_installed("ergm")
  nw <- as_network(test_network())
  fit <- ergm::ergm(nw ~ edges + nodefactor("race") + nodematch("grp"))
  m <- from_ergm(fit)
  expect_identical(unname(m$coef[names(stats::coef(fit))]), unname(stats::coef(fit)))
  expect_identical(unname(m$coef["nodefactor.race.B"]), 0)
})

test_that("unsupported terms, arguments and constraints are refused, by name", {
  x <- test_network()
  expect_error(ergm_spec(~ edges + gwesp(0.5, fixed = TRUE), x$attrs), "unsupported term: gwesp")
  expect_error(ergm_spec(~degrange(from = 1, to = 3), x$attrs), "unsupported term: degrange")
  expect_error(ergm_spec(~concurrent(by = "race"), x$attrs), "unsupported term: concurrent")
  expect_error(ergm_spec(~nodefactor("race", bogus = 1), x$attrs), "unsupported term")
  expect_error(ergm_spec(~nodefactor("sex"), x$attrs), "not among the nodes' attributes")
  expect_error(ergm_spec(~ nodefactor("age") + nodecov("age"), x$attrs), "both as categorical and as numeric")
  expect_error(ergm_spec(~edges, x$attrs, ~bd(maxout = 1)), "unsupported constraint")
})

test_that("blocks() become structural zeros, not statistics", {
  x <- test_network()
  spec <- ergm_spec(~ edges + nodefactor("race"), x$attrs, constraints = ~blocks("race", levels2 = c(1, 3)))
  expect_length(spec$names, 4)
  expect_identical(spec$spec$blocks[[1]]$pairs, list(list("B", "B"), list("H", "H")))
})

test_that("specs survive JSON", {
  x <- test_network()
  spec <- ergm_spec(~ edges + nodematch("grp", levels = c(2, 4)) + absdiff("age", pow = 2), x$attrs,
                    ~blocks(~race, levels2 = 2))
  back <- read_spec(spec_json(spec))
  expect_identical(back$names, spec$names)
  path <- tempfile(fileext = ".json")
  spec_json(spec, path)
  expect_identical(read_spec(path)$names, spec$names)
  # coded by labels: the same draws
  coef <- c(-4, 0.5, -0.001)
  expect_identical(simulate_exact(x$n, back, coef, x$attrs, seed = 3), simulate_exact(x$n, spec, coef, x$attrs, seed = 3))
})
