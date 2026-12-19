test_that("a rectangular grid reproduces isoband, including names and duplicates", {
  x <- seq(-3, 4, length.out = 13)
  y <- seq(0, 5, length.out = 7)
  n <- c(length(x), length(y))
  f <- function(x, y) x^2 / 2 + x - 3 * y
  z <- outer(y, x, function(y, x) f(x, y))

  levels <- c(a = 2.33, b = -6.7, c = 2.33, d = 100)
  expect_identical(
    isolines_f(f, range(x), range(y), levels, method = "grid", n = n),
    isoband::isolines(x, y, z, levels)
  )

  # Recycle one bound and reverse each pair whose high bound is smaller.
  high <- c(Inf, -10, -Inf, -10)
  expect_identical(
    isobands_f(f, range(x), range(y), -6.7, high, method = "grid", n = n),
    isoband::isobands(x, y, z, -6.7, high)
  )
})

test_that("a constant surface belongs only to the lower-inclusive band", {
  f <- function(x, y) rep(1L, length(x))
  lim <- c(0, 1)
  bands <- isobands_f(f, lim, lim, 0:1, 1:2, method = "grid", n = 3)
  expect_identical(bands[[1]], list(x = double(), y = double(), id = integer()))
  expect_equal(range(bands[[2]]$x), lim)
  expect_equal(range(bands[[2]]$y), lim)
})

expect_iso_level <- function(level) {
  expect_identical(names(level), c("x", "y", "id"))
  expect_type(level$x, "double")
  expect_type(level$y, "double")
  expect_type(level$id, "integer")
  expect_length(level$y, length(level$x))
  expect_length(level$id, length(level$x))
  expect_true(all(is.finite(c(level$x, level$y))))
}

for (method in c("quadtree", "trace")) {
  test_that(paste(method, "returns closed isolines and preserves empty levels"), {
    f <- function(x, y) x^2 + y^2
    lim <- c(-2, 2)
    lines <- isolines_f(
      f, lim, lim, c(1.9, 0.3, 1.9, 20),
      method = method, min_depth = 3, max_depth = 6
    )
    expect_identical(class(lines), c("isolines", "iso"))
    expect_identical(names(lines), c("1.9", "0.3", "1.9", "20"))
    for (level in lines) expect_iso_level(level)
    expect_length(lines[[4]]$id, 0)

    shapes <- isoband::iso_to_sfg(lines)
    expect_identical(unname(lengths(shapes)), c(1L, 1L, 1L, 0L))
    for (i in 1:3) {
      expect_s3_class(shapes[[i]], "MULTILINESTRING")
      path <- shapes[[i]][[1]]
      expect_equal(path[1, ], path[nrow(path), ])
    }
  })

  test_that(paste(method, "orients annulus boundaries for isoband consumers"), {
    f <- function(x, y) x^2 + y^2
    lim <- c(-2, 2)
    bands <- isobands_f(
      f, lim, lim, c(1.9, -Inf, 20), c(0.3, 0.3, 30),
      method = method, min_depth = 3, max_depth = 6
    )
    expect_identical(class(bands), c("isobands", "iso"))
    expect_identical(names(bands), c("0.3:1.9", "-Inf:0.3", "20:30"))
    for (level in bands) expect_iso_level(level)
    expect_length(bands[[3]]$id, 0)

    areas <- signed_ring_areas(bands[[1]])
    expect_length(areas, 2)
    expect_lt(min(areas), 0)
    expect_gt(sum(areas), 0)

    shapes <- isoband::iso_to_sfg(bands)
    expect_s3_class(shapes[[1]], "MULTIPOLYGON")
    expect_identical(unname(lengths(shapes)), c(1L, 1L, 0L))
    expect_length(shapes[[1]][[1]], 2)
    expect_length(shapes[[2]][[1]], 1)
  })
}
