test_that("two mask pinches keep disconnected interiors in separate rings", {
  # The central gap meets the outside at two points. The same set of
  # directed edges could also describe a shell of area 14 with a hole of 4.
  f <- function(x, y) {
    gap <- (x == 2 & y == 2) | (y == 0 & x %in% c(0, 4))
    ifelse(gap, NA_real_, 1)
  }
  b <- isobands_f(f, c(0, 4), c(0, 4), 0, 2, max_depth = 2)[[1]]
  expect_equal(sort(unname(signed_ring_areas(b))), c(2, 8))
})

test_that("a band search follows a mask across a finite edge", {
  # The window strip reveals the first missing point. The second is
  # across a shared edge with two finite endpoints of equal height.
  f <- function(x, y) ifelse(x %in% c(0, 2) & y == 2, NA_real_, 1)
  b <- isobands_f(f, c(0, 4), c(0, 4), 0, 2, min_depth = 0, max_depth = 2)
  expect_equal(sum(signed_ring_areas(b[[1]])), 16 - 2 - 4)
})

test_that("a nonmonotone projection bracket cannot jump to a separate disk", {
  # At x = 1/2 the chord's branch is at y = 31/64. A secant through
  # the lower probe and midpoint would land on the disk at y = 3/8.
  f <- function(x, y) {
    disk <- 1/32 - sqrt((x - 1/2)^2 + (y - 13/32)^2)
    branch <- 8 * (y - 1/2) + x * (1 - x) / 2
    pmax(disk, pmin(branch, (3 - 2 * y) / 16))
  }
  p <- isolines_f(f, 0:1, 0:1, method = "project", max_depth = 0,
                  project_depth = 1)[[1]]
  expect_equal(p$y, c(0.5, 0.5))
})

test_that("adaptive reconstructions honor the asymptotic saddle decision", {
  # The four heights are 10, -4, 1, -4 in cyclic order.
  # Their mean is positive but the bilinear saddle height is -6/19.
  f <- function(x, y) 10 * (1 - x) * (1 - y) + x * y -
    4 * (x * (1 - y) + (1 - x) * y)
  for (method in c("quadtree", "trace", "surface_nets", "dual", "project")) {
    b <- isobands_f(f, 0:1, 0:1, 0, Inf, method = method, max_depth = 0,
                    decider = "asymptotic")[[1]]
    expect_equal(length(unique(b$id)), 2L, info = method)
  }
})
