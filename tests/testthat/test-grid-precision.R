# These cases also reproduce in isoband 0.3.0 with the same samples.
test_that("the default grid connects high corners at an exact mean tie", {
  level <- 2^52
  f <- function(x, y) level + (2 - 3 * x) * (1 - y) + (5 * x - 3) * y
  b <- isobands_f(f, 0:1, 0:1, level, Inf, method = "grid", n = 2)[[1]]
  # Offsets 2, -1, 2, -3. Remove the two low triangles from the square.
  expect_equal(unname(signed_ring_areas(b)), 1 - ((1/3)^2 + (3/5)^2) / 2)
})

test_that("the grid interpolates between finite heights of opposite signs", {
  # The two endpoint values are finite even though their difference overflows.
  f <- function(x, y) 1e308 * (2 * x - 1)
  p <- isolines_f(f, 0:1, 0:1, method = "grid", n = 2)[[1]]
  b <- isobands_f(f, 0:1, 0:1, 0, Inf, method = "grid", n = 2)[[1]]
  expect_equal(p$x, c(0.5, 0.5))
  expect_equal(sum(signed_ring_areas(b)), 0.5)
})

test_that("a grid fallback reuses one rectangular batch in its original order", {
  calls <- 0L
  f <- function(x, y) {
    calls <<- calls + 1L
    1e308 * (2 * y - 1)
  }
  lines <- isolines_f(f, c(0, 2), 0:1, c(0, 0), method = "grid",
                      n = c(3, 2), track = TRUE)
  log <- evaluations(lines)
  expect_identical(calls, 1L)
  expect_equal(log$x, rep(0:2, each = 2))
  expect_equal(log$y, rep(0:1, 3))
  expect_equal(log$value, rep(c(-1e308, 1e308), 3))
  expect_identical(names(lines), c("0", "0"))
  expect_identical(lines[[1]], lines[[2]])
  expect_equal(lines[[1]]$y, rep(0.5, 3))
})
