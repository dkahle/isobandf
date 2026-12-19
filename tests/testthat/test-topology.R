expect_closed_loops <- function(line, n) {
  loops <- split(as.data.frame(line), line$id)
  expect_length(loops, n)
  for (loop in loops) {
    ends <- c(1L, nrow(loop))
    expect_equal(diff(loop$x[ends]), 0)
    expect_equal(diff(loop$y[ends]), 0)
  }
  loops
}

band_area <- function(band) abs(sum(signed_ring_areas(band)))

for (method in c("quadtree", "trace")) {
  test_that(paste(method, "recovers a circle crossing a seemingly uniform cell"), {
    # At depth 2 the corners of the cell left of x = 1/4 are all
    # outside. The midpoint of its right edge is inside the circle.
    f <- function(x, y) (x - 0.4)^2 + (y - 0.375)^2 - 0.17^2
    line <- isolines_f(f, 0:1, 0:1, 0, method = method,
                       min_depth = 2, max_depth = 6)[[1L]]
    expect_closed_loops(line, 1L)
    expect_lt(abs(min(line$x) - 0.23), 0.001)
    expect_lt(max(abs(f(line$x, line$y))), 1 / 64^2)
  })

  test_that(paste(method, "keeps disjoint loops separate"), {
    f <- function(x, y) pmin((x - 0.25)^2, (x - 0.75)^2) + (y - 0.5)^2
    line <- isolines_f(f, 0:1, 0:1, 0.16^2, method = method,
                       min_depth = 2, max_depth = 6)[[1L]]
    loops <- expect_closed_loops(line, 2L)
    expect_true(any(vapply(loops, function(g) all(g$x < 0.5), logical(1))))
    expect_true(any(vapply(loops, function(g) all(g$x > 0.5), logical(1))))
  })

  test_that(paste(method, "clips an open contour to a rectangular window"), {
    f <- function(x, y) y - 0.2 * x
    line <- isolines_f(f, c(-2, 2), 0:1, 0.5, method = method,
                       min_depth = 2, max_depth = 6)[[1L]]
    expect_length(unique(line$id), 1L)
    expect_equal(sort(line$x[c(1L, length(line$x))]), c(-2, 2))
    expect_lt(max(abs(f(line$x, line$y) - 0.5)), 1e-12)
  })

  test_that(paste(method, "tiles the window with a disk, annulus and exterior"), {
    f <- function(x, y) (x - 0.5)^2 + (y - 0.5)^2
    bands <- isobands_f(f, 0:1, 0:1, c(-1, 0.04, 0.16), c(0.04, 0.16, 1),
                        method = method, min_depth = 2, max_depth = 6)
    areas <- vapply(bands, band_area, numeric(1))
    expected <- c(pi * 0.04, pi * 0.12, 1 - pi * 0.16)
    expect_lt(max(abs(areas - expected)), 0.001)
    expect_equal(sum(areas), 1, tolerance = 1e-12)
  })
}
