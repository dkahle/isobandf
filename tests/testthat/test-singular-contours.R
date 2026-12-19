test_that("analytic paths pass through a stationary zero of each field", {
  for (offset in list(c(0, 0), c(1/8, -1/8), c(-0.07, 0.09))) {
    for (case in singular_contours(offset)) {
      p <- case$reference
      expect_true(all(abs(c(p$x, p$y)) <= 1))
      expect_lt(max(abs(case$f(p$x, p$y) - case$level)), 1e-14)
      at_point <- p$x == offset[1] & p$y == offset[2]
      expect_setequal(p$id[at_point], unique(p$id))

      # Both partial derivatives should vanish at the marked point.
      h <- c(-1, 1) * 1e-5
      x <- offset[1]
      y <- offset[2]
      expect_lt(abs(diff(case$f(x + h, y)) / diff(h)), 1e-8)
      expect_lt(abs(diff(case$f(x, y + h)) / diff(h)), 1e-8)
    }
  }
  for (bad in list(NULL, 1, c(0, NA), c(Inf, 1), c(-0.2, 0), "xy")) {
    expect_error(singular_contours(bad), "offset")
  }
})

trace_case <- function(case, method, depth = 5, ...) {
  isolines_f(case$f, case$xlim, case$ylim, case$level, method = method,
             n = 2^depth + 1, min_depth = 3, max_depth = depth, ...)[[1]]
}

# Compare exits independently of how the method pairs the branches.
open_ends <- function(p) {
  xy <- cbind(p$x, p$y)
  ends <- lapply(split(seq_along(p$id), p$id), function(i) {
    pair <- xy[range(i), , drop = FALSE]
    if (!all(pair[1, ] == pair[2, ])) pair
  })
  hits <- do.call(rbind, ends)
  if (is.null(hits)) return(numeric())
  as.vector(hits[order(hits[, 1], hits[, 2]), , drop = FALSE])
}

test_that("all methods retain the open branches and close the interior loops", {
  for (offset in list(c(0, 0), c(1, 3) / 64)) {
    for (case in singular_contours(offset)) {
      expected <- open_ends(case$reference)
      for (method in contour_methods) {
        label <- paste(case$title, method, paste(offset, collapse = ", "))
        p <- trace_case(case, method)
        expect_true(length(p$id) > 0 && all(is.finite(c(p$x, p$y))), info = label)
        hits <- open_ends(p)
        expect_equal(length(hits), length(expected), info = label)
        if (length(expected)) {
          expect_lt(max(abs(hits - expected)), (2 / 32)^2, label = label)
        } else {
          # A single surviving lobe would also have no open ends.
          error <- range(p$x) - range(case$reference$x)
          expect_lt(max(abs(error)), 2 / 32, label = label)
        }
      }
    }
  }
})

test_that("sampling a row through the tip resolves a displaced cusp", {
  cases <- singular_contours(c(0, 1/32))
  powers <- c(cusp = 3, higher_cusp = 5, tacnode = 4)
  for (name in names(powers)) {
    # At depth 5 the closest rows meet the branches at |x|^k = 4/32^2.
    first <- (4 / 32^2)^(1 / powers[[name]])
    for (method in contour_methods) {
      gap <- function(d) min(abs(trace_case(cases[[name]], method, d)$x))
      expect_lt(abs(gap(5) - first), 1/64, label = paste(method, name))
      expect_lte(gap(6), 1/64, label = paste(method, name))
    }
  }
})

test_that("a crossing can be located exactly while its branches turn", {
  # Look up the other end of the path starting on the bottom boundary.
  bottom_exit <- function(p) {
    i <- which(p$id == p$id[p$y == -1])
    end <- setdiff(range(i), which(p$y == -1))
    c(p$x[end], p$y[end])
  }
  case <- singular_contours()$crossing
  expect_equal(bottom_exit(case$reference), c(0, 1))
  for (method in c("dual", "triangles")) {
    p <- trace_case(case, method)
    expect_equal(sum(p$x == 0 & p$y == 0), 2)
    expect_equal(bottom_exit(p), c(1, 0))
  }

  # Moving into a saddle cell distinguishes diagonal and mean decisions.
  moved <- singular_contours(c(1, 3) / 64)$crossing
  expect_equal(bottom_exit(trace_case(moved, "triangles")), c(1, 3/64))
  expect_equal(bottom_exit(trace_case(moved, "quadtree")), c(-1, 3/64))
})
