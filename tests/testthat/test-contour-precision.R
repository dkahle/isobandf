test_that("a steep far probe does not excuse a large projection error", {
  # The increasing transform of h preserves its zero set. The crossing
  # of the chord normal is exactly representable even after translation.
  origin <- 2^40
  f <- function(x, y) {
    h <- (y - origin) - 0.5 - 0.5 * x * (1 - x)
    h + 8000 * pmax(h, 0)^3
  }
  p <- isolines_f(f, 0:1, origin + 0:1, method = "project",
                  max_depth = 0, project_depth = 1)[[1]]
  expect_equal(p$y - origin, c(0.5, 0.625, 0.5))
})

test_that("shifting a bilinear saddle preserves the exact asymptotic tie", {
  # Corner heights are 1, -3, 1, -3. The two diagonal products after
  # subtracting the level are both 4. Both low corners are cut off.
  f <- function(x, y) 2 * (2 * x - 1) * (2 * y - 1) - 1
  b <- isobands_f(f, 0:1, 0:1, -1, Inf, max_depth = 0,
                  decider = "asymptotic")[[1]]
  expect_equal(unname(signed_ring_areas(b)), 3/4)
})

test_that("the mean decider connects high corners at an exact tie", {
  # Each of the offsets 2, -1, 1, -2 survives rounding at this height.
  level <- 2^52
  f <- function(x, y) level + (2 - 3 * x) * (1 - 2 * y)
  b <- isobands_f(f, 0:1, 0:1, level, Inf, max_depth = 0)[[1]]
  expect_equal(unname(signed_ring_areas(b)), 3/4)
})

test_that("a small change in level can switch a saddle's connectivity", {
  # Subtracting the level from each corner would round away this shift.
  for (direction in c(-1, 1)) {
    f <- function(x, y) direction * (1 - 2 * x) * (1 - 2 * y)
    for (method in c("quadtree", "grid")) {
      for (rule in c("mean", "asymptotic")) {
        bands <- isobands_f(f, 0:1, 0:1, c(-2^-100, 0, 2^-100), Inf,
                            method = method, decider = rule, max_depth = 0, n = 2)
        rings <- vapply(bands, function(b) length(unique(b$id)), integer(1))
        expect_identical(unname(rings), c(1L, 1L, 2L), info = paste(method, rule))
      }
    }
  }
})

test_that("cancellation in a saddle sum or product preserves its sign", {
  count <- function(z, rule) {
    f <- function(x, y) z[1 + x + y * (3 - 2 * x)]
    b <- isobands_f(f, 0:1, 0:1, 0, Inf, max_depth = 0, decider = rule)[[1]]
    length(unique(b$id))
  }
  # The unscaled mean is -2^-54 and the unscaled determinant in
  # the second example is -2^-104, even though both can round to zero.
  for (scale in 2^c(-900, 0, 900)) {
    expect_equal(count(scale * c(1, -1 - 2^-52, 3, -3), "mean"), 2L)
    z <- scale * c(1 + 2^-52, -1, 1 - 2^-52, -1)
    expect_equal(count(z, "mean"), 1L)
    expect_equal(count(z, "asymptotic"), 2L)
  }
})
