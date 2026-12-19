test_that("bands on either side of a singular level tile the square", {
  # Integrate the vertical width of f < 0 over [-1, 1].
  negative <- c(
    cusp = 2 / 5, higher_cusp = 2 / 7, tacnode = 2 / 3,
    crossing = 2, oblique = 3 / 4, triple = 2,
    eight = 4 * 0.75^2 / 3, circles = 2 * pi * 0.375^2
  )
  # Moving halfway between mesh rows leaves all eight areas unchanged.
  for (dy in c(0, 1 / 64)) {
    cases <- singular_contours(c(0, dy))
    for (name in names(negative)) {
      case <- cases[[name]]
      for (method in contour_methods) {
        bands <- isobands_f(
          case$f, case$xlim, case$ylim, c(-Inf, case$level), c(case$level, Inf),
          method = method, n = 65, max_depth = 6
        )
        areas <- vapply(bands, function(b) sum(signed_ring_areas(b)), numeric(1))
        label <- paste(method, name, "at y =", dy)
        expect_equal(sum(areas), 4, tolerance = 1e-12, info = label)
        expect_lt(abs(areas[[1]] - negative[[name]]), 0.007, label = label)
      }
    }
  }
})

test_that("sampling the contact point separates the two tangent disks", {
  rings <- function(offset, depth) {
    case <- singular_contours(offset)$circles
    band <- isobands_f(case$f, case$xlim, case$ylim, -Inf, case$level,
                       method = "quadtree", min_depth = 3, max_depth = depth)
    signed_ring_areas(band[[1]])
  }

  # At depth 5 the shifted mesh misses the narrow gap between the disks.
  # Two more subdivisions put their contact point back on the mesh.
  offset <- c(1, 3) / 64
  expect_length(rings(c(0, 0), 5), 2)
  expect_length(rings(offset, 5), 1)
  areas <- rings(offset, 7)
  expect_length(areas, 2)
  expect_lt(max(abs(areas - pi * (3 / 8)^2)), 0.001)
})
