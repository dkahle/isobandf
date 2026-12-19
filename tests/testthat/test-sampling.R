test_that("the evaluation log replays the actual calls, including refinement", {
  for (method in c("quadtree", "trace", "grid", "triangles",
                   "surface_nets", "dual", "project")) {
    calls <- list()
    f <- function(x, y, scale) {
      calls[[length(calls) + 1L]] <<- cbind(x, y)
      scale * (x^2 + y^2)
    }
    obj <- isobands_f(f, c(-1, 1), c(-1, 1), c(0.1, 0.6), c(0.6, 1),
                      method = method, track = TRUE, refine = 3, n = 17,
                      min_depth = 2, max_depth = 4, scale = 2)
    log <- evaluations(obj)
    expect_identical(log$order, seq_len(nrow(log)))
    expect_identical(log$batch, rep(seq_along(calls), vapply(calls, nrow, 0L)))
    expect_equal(as.matrix(log[c("x", "y")]), do.call(rbind, calls))
    expect_equal(log$value, 2 * (log$x^2 + log$y^2))
    expect_identical(anyDuplicated(log[c("x", "y")]), 0L)
    expect_true(all(abs(log$x) <= 1 & abs(log$y) <= 1))
    expect_true("refine" %in% log$stage)
    if (method == "dual") expect_true("normal" %in% log$stage)
  }
})

test_that("adaptive searches use fewer points and share work across levels", {
  lim <- c(-1, 1)
  for (method in c("quadtree", "trace")) {
    search <- function(levels) {
      isolines_f(function(x, y) x^2 + y^2, lim, lim, levels, method = method,
                 track = TRUE, max_depth = 7)
    }
    a <- search(0.45)
    b <- search(c(0.45, 0.45))
    expect_identical(evaluations(a), evaluations(b))
    expect_lt(nrow(evaluations(a)), 129^2 / 4)
    expect_identical(a, search(0.45))
  }
})

test_that("all function conventions work without speculative calls", {
  make <- function(f, input) {
    isolines_f(f, 0:1, 0:1, 0.35, input = input, max_depth = 4)
  }
  a <- make(function(x, y) x^2 + y^2, "xy")
  expect_null(evaluations(a))
  expect_identical(make(function(d) d$x^2 + d$y^2, "data.frame"), a)
  expect_identical(make(function(p) sum(p^2), "point"), a)
  expect_identical(make(function(x, y) x^2 + y^2, "scalar"), a)
  b <- isolines_f(function(x, y) stop("unreachable"), 0:1, 0:1, numeric(),
                  track = TRUE)
  expect_length(b, 0L)
  expect_equal(nrow(evaluations(b)), 0L)
})

test_that("invalid arguments fail clearly before sampling", {
  f <- function(x, y) stop("should not run")
  bad <- function(...) isolines_f(f, 0:1, 0:1, ...)
  expect_error(isolines_f(1, 0:1, 0:1), "function")
  expect_error(isolines_f(f, 1:0, 0:1), "xlim")
  expect_error(isolines_f(f, 0:1, c(0, Inf)), "ylim")
  expect_error(isobands_f(f, 0:1, 0:1, 1:3, 2:3), "length")
  expect_error(bad(levels = NA_real_), "levels")
  expect_error(bad(min_depth = 6, max_depth = 4), "min_depth")
  expect_error(bad(max_depth = 1.5), "max_depth")
  expect_error(bad(n = c(2, 1), method = "grid"), "n`")
  expect_error(bad(lipschitz = -1), "lipschitz")
  expect_error(bad(method = "trace", lipschitz = 1), "quadtree")
  expect_error(bad(refine = -1), "refine")
  expect_error(bad(track = 1), "track")
})
