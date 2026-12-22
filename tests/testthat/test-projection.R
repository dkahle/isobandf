test_that("normal projection reduces the error between contour vertices", {
  f <- function(x, y) x^2 + y^2
  lim <- c(-1.5, 1.5)
  circle <- function(depth) {
    isolines_f(f, lim, lim, 1, method = "project", project_depth = depth,
               min_depth = 3, max_depth = 4, refine = 14, track = TRUE)
  }
  chord_error <- function(line) {
    x <- line$x
    y <- line$y
    xm <- (x[-1] + x[-length(x)]) / 2
    ym <- (y[-1] + y[-length(y)]) / 2
    max(abs(f(xm, ym) - 1))
  }
  straight <- circle(0)
  projected <- circle(2)
  expect_lt(chord_error(projected[[1]]), chord_error(straight[[1]]) / 8)
  expect_lt(max(abs(f(projected[[1]]$x, projected[[1]]$y) - 1)), 1e-9)
  log <- evaluations(projected)
  expect_true(any(log$stage == "project"))
  expect_true(all(abs(log$x) <= 1.5 & abs(log$y) <= 1.5))
  expect_false(anyDuplicated(log[c("x", "y")]) > 0)
})

test_that("projection is as accurate far from the origin", {
  # The circle of radius 0.6 around the center of each window.
  radial_error <- function(center, half) {
    f <- function(x, y) ((x - center) / half)^2 + (y / half)^2
    p <- isolines_f(f, center + c(-half, half), c(-half, half), 0.36,
                    method = "project")[[1]]
    x <- (p$x - center) / half
    y <- p$y / half
    middle <- sqrt((x[-1] + x[-length(x)])^2 + (y[-1] + y[-length(y)])^2) / 2
    max(abs(c(sqrt(x^2 + y^2), middle) - 0.6))
  }
  # Two rounds of halving leave a sixteenth of the error of the first chord,
  # which is at most the diagonal of a cell.
  expected <- 0.6 * (1 - cos(asin(sqrt(2) / 256 / 0.6) / 4))
  expect_lt(radial_error(0, 1), expected)
  expect_lt(radial_error(2005, 15), expected)
  expect_lt(radial_error(-97, 1), expected)
})

test_that("projection keeps straight segments and skips invalid predictors", {
  line <- function(f, depth) {
    isolines_f(f, 0:1, 0:1, method = "project", project_depth = depth,
               min_depth = 0, max_depth = 0)
  }
  affine <- function(x, y) y - x
  masked <- function(x, y) ifelse(x == 0.5 & y == 0.5, NA_real_, y - x^2)
  expect_identical(line(affine, 2), line(affine, 0))
  expect_identical(line(masked, 2), line(masked, 0))
})

test_that("a missing value at the root invalidates a tentative correction", {
  origin <- 2^40
  f <- function(x, y) {
    h <- (y - origin) - 0.5 - 0.5 * x * (1 - x)
    ifelse(x == 0.5 & h == 0, NA_real_, h + 8000 * pmax(h, 0)^3)
  }
  p <- isolines_f(f, 0:1, origin + 0:1, method = "project",
                  max_depth = 0, project_depth = 1)[[1]]
  expect_equal(p$y - origin, c(0.5, 0.5))
})

test_that("adjacent projected bands share exactly the same contour", {
  f <- function(x, y) x^2 + y^2
  lim <- c(-1.5, 1.5)
  bands <- isobands_f(f, lim, lim, c(-Inf, 1), c(1, Inf), method = "project",
                      min_depth = 3, max_depth = 4)
  disk <- bands[[1]]
  outside <- bands[[2]]
  hole <- abs(outside$x) < 1.5 & abs(outside$y) < 1.5
  expect_gt(length(disk$x), 50)
  expect_identical(
    sort(complex(real = disk$x, imaginary = disk$y)),
    sort(complex(real = outside$x[hole], imaginary = outside$y[hole]))
  )
})
