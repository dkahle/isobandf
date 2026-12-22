test_that("dual contouring recovers corners inside cells", {
  box <- function(x, y) pmax(abs(x) - 0.73, abs(y) - 0.64)
  lim <- c(-1, 1)
  corners <- function(method) {
    shape <- isolines_f(box, lim, lim, method = method, max_depth = 4,
                        refine = 10, track = TRUE)
    p <- shape[[1]]
    expect_equal(p$x[1], tail(p$x, 1))
    expect_equal(p$y[1], tail(p$y, 1))
    min(sqrt((p$x - 0.73)^2 + (p$y - 0.64)^2))
  }
  expect_lt(corners("dual"), 1e-10)
  expect_gt(corners("surface_nets"), 0.01)
  expect_gt(corners("quadtree"), 0.01)

  shape <- isobands_f(box, lim, lim, -Inf, 0, method = "dual", max_depth = 4)
  expect_equal(sum(signed_ring_areas(shape[[1]])), 4 * 0.73 * 0.64)
})

test_that("dual contouring recovers a tilted corner in any units", {
  # Two perpendicular sides meet at (0.4, 0.3), rotated by 0.6 radians.
  turn <- cbind(c(cos(0.6), sin(0.6)), c(-sin(0.6), cos(0.6)))
  tip <- turn %*% c(0.4, 0.3)
  for (unit in 10^c(-6, 0, 6)) {
    f <- function(x, y) {
      p <- cbind(x, y / unit) %*% turn
      pmax(p[, 1] - 0.4, p[, 2] - 0.3)
    }
    p <- isolines_f(f, c(-1, 1), c(-1, 1) * unit, method = "dual", max_depth = 4)[[1]]
    expect_lt(min(sqrt((p$x - tip[1])^2 + (p$y / unit - tip[2])^2)), 1e-9)
  }
})

test_that("regular triangulation resolves a saddle using its diagonal", {
  f <- function(x, y) (x - 0.5) * (y - 0.5)
  triangular <- isolines_f(f, 0:1, 0:1, 0, method = "triangles", n = 2)[[1]]
  expect_length(unique(triangular$id), 2L)
  expect_equal(sort(triangular$x), c(0, 0.5, 0.5, 1))
  expect_equal(sort(triangular$y), c(0, 0.5, 0.5, 1))
  f <- function(x, y) 10 * (1 - x) * (1 - y) + x * y -
    4 * (x * (1 - y) + (1 - x) * y)
  # Positive corner mean but negative bilinear saddle value.
  count <- function(decider) {
    b <- isobands_f(f, 0:1, 0:1, 0, Inf, max_depth = 0, decider = decider)
    length(unique(b[[1]]$id))
  }
  expect_identical(count("mean"), 1L)
  expect_identical(count("asymptotic"), 2L)
})

test_that("a Lipschitz bound helps discover a hidden component", {
  f <- function(x, y) sqrt((x - 0.375)^2 + (y - 0.375)^2)
  search <- function(bound) {
    isolines_f(f, 0:1, 0:1, 0.04, min_depth = 2, max_depth = 7,
               lipschitz = bound, track = TRUE)
  }
  expect_length(search(NULL)[[1]]$id, 0L)
  found <- search(1)
  expect_identical(unique(found[[1]]$id), 1L)
  expect_lt(nrow(evaluations(found)), 129^2)
  expect_equal(range(found[[1]]$x), 0.375 + c(-0.04, 0.04))
})

test_that("bisection sharpens continuous and binary boundaries", {
  for (method in c("trace", "quadtree", "grid", "triangles")) {
    error <- function(f, steps) {
      p <- isolines_f(f, 0:1, 0:1, method = method, levels = 0.5,
                      n = 9, max_depth = 3, refine = steps)[[1L]]
      max(abs(p$x - sqrt(0.5)))
    }
    smooth <- function(x, y) x^2
    step <- function(x, y) x^2 >= 0.5
    capped <- function(x, y) pmin(x^2, 0.5) # flat exactly at the level
    expect_lt(error(smooth, 10), error(smooth, 0) / 1e4)
    expect_lt(error(step, 10), 1 / (8 * 2^10))
    expect_lt(error(capped, 10), 1 / (8 * 2^10))
  }
})

test_that("all methods clip to the window and tile finite cells around masks", {
  # Four cells are excluded at the interior missing point.
  f <- function(x, y) ifelse(x == 0.5 & y == 0.5, NA_real_, x + 2 * y)
  for (method in c("quadtree", "trace", "triangles", "grid",
                   "dual", "surface_nets", "project")) {
    b <- isobands_f(f, 0:1, 0:1, c(-Inf, 1.25), c(1.25, Inf),
                    method = method, n = 9, max_depth = 3)
    expect_equal(sum(unlist(lapply(b, signed_ring_areas))), 1 - 4 / 64)
    p <- isolines_f(f, 0:1, 0:1, 0.27, method = method, n = 9, max_depth = 3)[[1]]
    expect_equal(sort(p$x[c(1, length(p$x))]), c(0, 0.27))
    expect_equal(sort(p$y[c(1, length(p$y))]), c(0, 0.135))
  }
})

test_that("mask pinches and zero width bands do not produce self-touching rings", {
  f <- function(x, y) ifelse(x == y & x %in% c(0, 2), NA_real_, 1)
  b <- isobands_f(f, c(0, 4), c(0, 4), 0, 2, max_depth = 2)[[1L]]
  expect_equal(sort(unname(signed_ring_areas(b))), c(-4, 15))
  zero <- isobands_f(function(x, y) -x^2, c(-1, 1), c(-1, 1), 0, Inf)
  expect_length(zero[[1L]]$id, 0L)
})

test_that("a band with equal endpoints is empty for every method", {
  ends <- c(-Inf, 1, 1.3, Inf)
  for (method in contour_methods) {
    b <- isobands_f(function(x, y) x + y, 0:1, 0:1, c(ends, 1), c(ends, 1.3),
                    method = method, n = 5, max_depth = 2)
    expect_identical(names(b), c("-Inf:-Inf", "1:1", "1.3:1.3", "Inf:Inf", "1:1.3"))
    expect_identical(unique(unname(unclass(b)[1:4])),
                     list(list(x = double(), y = double(), id = integer())))
    expect_equal(sum(signed_ring_areas(b[[5]])), (1 - 0.7^2) / 2)
  }
})
