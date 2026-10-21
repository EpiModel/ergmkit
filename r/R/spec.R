## Model specs from ergm formulas and fits. The spec (a list, sent to Rust as
## JSON) keeps every level of every term; the R side only parses formulas and
## finds the attributes' levels. Names, coefficient matching and validation
## are the Rust crate's (`ergmkit::ModelSpec`), shared by every binding.

#' The model spec of an ergm formula
#'
#' Turns an ergm formula into an ergmkit model spec: the language-agnostic
#' description the Rust engine builds its model from (JSON, see
#' [spec_json()]). The spec keeps every level of every term (ergm's
#' `levels = TRUE`), so it does not depend on which levels a fit dropped; a
#' fit's coefficients map onto it by name ([spec_coefs()]).
#'
#' Terms: `edges`, `nodematch` (`diff`, `levels`), `nodefactor`, `nodemix`,
#' `nodecov`, `absdiff` (`pow`), `concurrent`, `degrange(from)` and
#' `isolates`, each possibly in `offset()`, with attributes named by a string
#' (or a one-variable formula, `~race`). Level selections (`levels`,
#' `levels2`, `base`) keep every level in the spec; the statistics they drop
#' get coefficient 0. Constraints: `blocks(attr, levels2 = ...)`, as
#' structural zeros. Any other term, argument or constraint is an error that
#' names it.
#'
#' @param formula An ergm formula; its left-hand side, if any, is ignored.
#' @param attrs The nodes' attributes: a named list, a data frame, or a
#'   `network` or `networkLite` object. They give the levels of each
#'   categorical attribute: its sorted unique values, as ergm takes them.
#' @param constraints `NULL` or `~.` for none, or a formula of `blocks()`
#'   terms.
#' @return An `ergmkit_spec`: `spec` (the spec, as a list), `json` (the same,
#'   as JSON), `names` (ergm's names of the statistics) and `values` (each
#'   categorical attribute's levels as values, to code the nodes).
#' @examples
#' attrs <- list(race = rep(c("B", "H", "W"), 20), age = 20 + 1:60 %% 30)
#' s <- ergm_spec(~ edges + nodefactor("race") + absdiff("age"), attrs)
#' s$names
#' @export
ergm_spec <- function(formula, attrs, constraints = NULL) {
  attrs <- node_attrs(attrs)
  env <- environment(formula) %||% parent.frame()
  values <- list()
  levels_of <- function(a) {
    if (is.null(values[[a]])) {
      x <- attrs[[a]]
      if (is.null(x)) stop("attribute `", a, "` is not among the nodes' attributes", call. = FALSE)
      if (anyNA(x)) stop("attribute `", a, "` has missing values", call. = FALSE)
      values[[a]] <<- sort(unique(x))
    }
    values[[a]]
  }
  terms <- lapply(rhs_terms(formula), compile_term, env = env, levels_of = levels_of)
  blocks <- compile_blocks(constraints, levels_of)
  kinds <- list()
  for (t in c(terms, blocks)) {
    if (is.null(t$attr)) next
    if (!is.null(kinds[[t$attr]]) && kinds[[t$attr]] != t$kind) {
      stop("attribute `", t$attr, "` is used both as categorical and as numeric", call. = FALSE)
    }
    kinds[[t$attr]] <- t$kind
  }
  attributes <- lapply(names(kinds), function(a) {
    if (kinds[[a]] == "numeric") {
      if (!is.numeric(attrs[[a]])) stop("attribute `", a, "` is not numeric", call. = FALSE)
      list(name = a, numeric = TRUE)
    } else {
      list(name = a, levels = as.list(as.character(levels_of(a))))
    }
  })
  spec <- list(ergmkit = 1L, attributes = attributes, terms = lapply(terms, `[[`, "term"))
  if (length(blocks)) spec$blocks <- lapply(blocks, `[[`, "term")
  new_spec(spec, values[names(kinds)[unlist(kinds) == "categorical"]])
}

new_spec <- function(spec, values, json = NULL) {
  json <- json %||% as.character(jsonlite::toJSON(spec, auto_unbox = TRUE, digits = NA))
  structure(list(spec = spec, json = json, names = .Call(wrap__rs_spec_names, json), values = values),
            class = "ergmkit_spec")
}

#' @export
print.ergmkit_spec <- function(x, ...) {
  a <- vapply(x$spec$attributes, function(a) {
    if (isTRUE(a$numeric)) paste0(a$name, " (numeric)") else paste0(a$name, " (", length(a$levels), " levels)")
  }, "")
  cat("ergmkit model spec:", length(x$spec$terms), "terms,", length(x$names), "statistics\n")
  if (length(a)) cat("attributes:", paste(a, collapse = ", "), "\n")
  if (length(x$spec$blocks)) cat("blocks on:", paste(vapply(x$spec$blocks, `[[`, "", "attr"), collapse = ", "), "\n")
  cat("statistics:", paste(x$names, collapse = " "), "\n")
  invisible(x)
}

#' A spec as JSON, and back
#'
#' The JSON is the Rust crate's format (`ergmkit::ModelSpec`), the same for
#' every binding: a spec written from R can be read in another language.
#'
#' @param spec An `ergmkit_spec`.
#' @param file A path to write to, or `NULL` to return the text.
#' @param json JSON text, or a path to a JSON file.
#' @return `spec_json()`: the JSON text (invisibly when written to `file`).
#'   `read_spec()`: an `ergmkit_spec`.
#' @export
spec_json <- function(spec, file = NULL) {
  text <- jsonlite::prettify(spec$json, indent = 2)
  if (is.null(file)) return(text)
  writeLines(text, file)
  invisible(text)
}

#' @rdname spec_json
#' @export
read_spec <- function(json) {
  if (length(json) == 1 && !grepl("[{]", json) && file.exists(json)) json <- readLines(json, warn = FALSE)
  json <- paste(json, collapse = "\n")
  spec <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  values <- list()
  for (a in spec$attributes) if (!isTRUE(a$numeric)) values[[a$name]] <- unlist(a$levels)
  new_spec(spec, values, json)
}

#' Coefficients of a spec's statistics
#'
#' Maps a fit's coefficients onto a spec's statistics: by name (ergm's names,
#' `offset()` stripped), the statistics the fit dropped getting 0; or in
#' order, when `coef` has no names and one value per statistic.
#'
#' @param spec An `ergmkit_spec`.
#' @param coef The coefficients, e.g. `coef(fit)` or a netest's `coef.form`.
#' @return The coefficient vector, one per statistic, named.
#' @export
spec_coefs <- function(spec, coef) {
  out <- stats::setNames(numeric(length(spec$names)), spec$names)
  out[coef_index(spec, coef)] <- coef
  out
}

#' The positions among a spec's statistics of a fit's coefficients: by name,
#' or in order when they have no names
#' @noRd
coef_index <- function(spec, coef) {
  if (is.null(names(coef))) {
    if (length(coef) != length(spec$names)) {
      stop(length(coef), " unnamed coefficients for ", length(spec$names), " statistics", call. = FALSE)
    }
    return(seq_along(coef))
  }
  .Call(wrap__rs_coef_index, spec$json, names(coef))
}

#' Specs and coefficients of fitted models
#'
#' `from_netest()`: the formation and persistence specs of an EpiModel netest
#' fit and their coefficients (the persistence ones `coef.diss$coef.adj`, as
#' `EpiModel::simulate_dat()` uses them). A duration of 1 has no persistence
#' model. `from_ergm()`: the spec of an ergm fit and its coefficients.
#'
#' @param est A netest object (`EpiModel::netest()`).
#' @param fit An `ergm` object.
#' @param attrs The nodes' attributes, as in [ergm_spec()]; by default those
#'   of the fit's network.
#' @return `from_netest()`: a list of `formation`, `persistence` (or `NULL`),
#'   `coef_form`, `coef_pers` (or `NULL`) and `duration`. `from_ergm()`: a list
#'   of `spec` and `coef`.
#' @export
from_netest <- function(est, attrs = NULL) {
  attrs <- attrs %||% est$newnetwork %||% est$fit$network
  form <- ergm_spec(est$formation, attrs, est$constraints)
  duration <- est$coef.diss$duration[1]
  pers <- if (duration > 1) ergm_spec(est$coef.diss$dissolution, attrs)
  list(formation = form, persistence = pers, coef_form = spec_coefs(form, est$coef.form),
       coef_pers = if (!is.null(pers)) spec_coefs(pers, est$coef.diss$coef.adj), duration = duration)
}

#' @rdname from_netest
#' @export
from_ergm <- function(fit, attrs = NULL) {
  spec <- ergm_spec(fit$formula, attrs %||% fit$network, fit$constraints)
  list(spec = spec, coef = spec_coefs(spec, stats::coef(fit)))
}

## Formula parsing --------------------------------------------------------------

#' The nodes' attributes as a named list
#' @noRd
node_attrs <- function(x) {
  if (inherits(x, "network")) {
    names <- network::list.vertex.attributes(x)
    return(stats::setNames(lapply(names, function(a) network::get.vertex.attribute(x, a)), names))
  }
  as.list(x)
}

#' The terms of a formula's right-hand side
#' @noRd
rhs_terms <- function(formula) {
  rhs <- formula[[length(formula)]]
  split <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3) c(split(e[[2]]), split(e[[3]])) else list(e)
  }
  split(rhs)
}

## the signatures of the supported ergm terms (ergm 4), for matching their
## arguments as ergm does
term_signatures <- list(
  edges = function() NULL,
  nodematch = function(attr, diff = FALSE, keep = NULL, levels = NULL) NULL,
  nodefactor = function(attr, base = 1, levels = -1) NULL,
  nodemix = function(attr, base = NULL, b1levels = NULL, b2levels = NULL, levels = NULL, levels2 = -1) NULL,
  nodecov = function(attr) NULL,
  absdiff = function(attr, pow = 1) NULL,
  concurrent = function(by = NULL, levels = NULL) NULL,
  degrange = function(from, to = Inf, by = NULL, homophily = FALSE, levels = NULL) NULL,
  isolates = function() NULL
)

#' One term: its spec (`term`), the attribute it reads and its kind
#' @noRd
compile_term <- function(t, env, levels_of) {
  if (is.call(t) && identical(t[[1]], as.name("offset"))) t <- t[[2]]
  name <- if (is.call(t)) as.character(t[[1]]) else as.character(t)
  unsupported <- function(why = "") stop("unsupported term: ", deparse1(t), why, call. = FALSE)
  sig <- term_signatures[[name]]
  if (is.null(sig)) unsupported()
  call <- if (is.call(t)) t else as.call(list(t))
  matched <- tryCatch(match.call(sig, call), error = function(e) unsupported(paste0(" (", conditionMessage(e), ")")))
  args <- lapply(as.list(matched)[-1], eval, envir = env)
  given <- function(a) !is.null(args[[a]])
  attr <- if (given("attr")) attr_name(args[["attr"]], unsupported)
  cat_term <- function(term) list(term = term, attr = attr, kind = "categorical")
  switch(name,
    edges = list(term = list(term = "edges")),
    nodematch = {
      if (given("keep")) unsupported(" (keep: use levels)")
      out <- cat_term(list(term = "nodematch", attr = attr))
      if (isTRUE(args[["diff"]])) {
        out$term$diff <- TRUE
      } else if (given("levels") && !isTRUE(args[["levels"]])) {
        out$term$levels <- as.list(as.character(select_levels(args[["levels"]], levels_of(attr), unsupported)))
      }
      levels_of(attr)
      out
    },
    nodefactor = {
      if (is.list(args[["levels"]])) unsupported(" (grouped levels)")
      levels_of(attr)
      cat_term(list(term = "nodefactor", attr = attr))
    },
    nodemix = {
      if (given("b1levels") || given("b2levels")) unsupported(" (bipartite levels)")
      if (is.character(args[["levels2"]]) || is.matrix(args[["levels2"]])) unsupported(" (grouped levels2)")
      levels_of(attr)
      cat_term(list(term = "nodemix", attr = attr))
    },
    nodecov = list(term = list(term = "nodecov", attr = attr), attr = attr, kind = "numeric"),
    absdiff = {
      pow <- args[["pow"]] %||% 1
      if (!is.numeric(pow) || length(pow) != 1) unsupported(" (pow)")
      term <- list(term = "absdiff", attr = attr)
      if (pow != 1) term$pow <- pow
      list(term = term, attr = attr, kind = "numeric")
    },
    concurrent = {
      if (given("by")) unsupported(" (by an attribute)")
      list(term = list(term = "concurrent"))
    },
    degrange = {
      from <- args[["from"]]
      if (length(from) != 1 || !is.infinite(args[["to"]] %||% Inf) || given("by") || isTRUE(args[["homophily"]])) {
        unsupported(" (one `from`, to = Inf, no `by`)")
      }
      list(term = list(term = "degrange", from = as.integer(from)))
    },
    isolates = list(term = list(term = "isolates"))
  )
}

#' An attribute given as a string or as a one-variable formula
#' @noRd
attr_name <- function(a, unsupported) {
  if (is.character(a) && length(a) == 1) return(a)
  if (inherits(a, "formula") && length(a) == 2 && is.name(a[[2]])) return(as.character(a[[2]]))
  unsupported(" (attribute: a name, or a formula of one variable)")
}

#' ergm's level selection (`ergm_attr_levels()`): NULL or TRUE keep every
#' level, FALSE none, a logical vector selects; positive numbers are positions
#' in the sorted values and negative ones drop positions, unless in `I()`;
#' other values are matched directly
#' @noRd
select_levels <- function(spec, all, unsupported) {
  if (is.null(spec) || isTRUE(spec)) return(all)
  if (is.function(spec) || is.list(spec)) unsupported(" (levels as a function or a list)")
  if (is.logical(spec)) return(all[rep_len(spec, length(all))])
  if (is.numeric(spec) && !inherits(spec, "AsIs")) return(all[spec])
  all[as.character(all) %in% as.character(unclass(spec))]
}

#' The `blocks()` terms of a constraints formula, as block specs
#' @noRd
compile_blocks <- function(constraints, levels_of) {
  if (is.null(constraints)) return(list())
  out <- list()
  for (t in rhs_terms(constraints)) {
    name <- if (is.call(t)) as.character(t[[1]]) else as.character(t)
    if (name == ".") next
    if (name != "blocks") stop("unsupported constraint: ", deparse1(t), call. = FALSE)
    sig <- function(attr = NULL, levels = NULL, levels2 = FALSE, b1levels = NULL, b2levels = NULL) NULL
    args <- lapply(as.list(match.call(sig, t))[-1], eval, envir = environment(constraints))
    attr <- attr_name(args[["attr"]], function(why) stop("unsupported constraint: ", deparse1(t), why, call. = FALSE))
    all <- levels_of(attr)
    sel <- select_levels(args[["levels"]], all, function(why) stop("blocks(): levels", why, call. = FALSE))
    if (!length(sel)) next
    # the pairs of selected levels (row <= col, by col), as ergm lists them
    pairs <- do.call(rbind, lapply(seq_along(sel), function(j) cbind(seq_len(j), j)))
    no_groups <- function(why) stop("blocks(): levels2", why, call. = FALSE)
    pairs <- pairs[select_levels(args[["levels2"]] %||% FALSE, seq_len(nrow(pairs)), no_groups), , drop = FALSE]
    if (!nrow(pairs)) next
    labels <- as.character(sel)
    pairs <- lapply(seq_len(nrow(pairs)), function(k) as.list(labels[pairs[k, ]]))
    out[[length(out) + 1]] <- list(term = list(attr = attr, pairs = pairs), attr = attr, kind = "categorical")
  }
  out
}
