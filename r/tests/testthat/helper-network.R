## A small undirected network with categorical and numeric attributes, and some
## edges, for comparisons with ergm
test_network <- function(n = 60, n_edges = 70, seed = 1) {
  set.seed(seed)
  attrs <- list(race = sample(c("B", "H", "W"), n, TRUE), grp = sample(1:4, n, TRUE),
                age = round(runif(n, 15, 65), 1))
  pairs <- t(combn(n, 2))
  el <- pairs[sort(sample(nrow(pairs), n_edges)), ]
  list(n = n, attrs = attrs, el = el)
}

as_network <- function(x) {
  nw <- network::network.initialize(x$n, directed = FALSE)
  for (a in names(x$attrs)) nw <- network::set.vertex.attribute(nw, a, x$attrs[[a]])
  network::add.edges(nw, x$el[, 1], x$el[, 2])
}

## ergm's statistics of the one-sided formula `full` on the network of `el`
ergm_stats <- function(full, x, el) {
  net <- as_network(list(n = x$n, attrs = x$attrs, el = el))
  f <- stats::update(full, net ~ .)
  environment(f) <- environment()
  summary(f)
}
