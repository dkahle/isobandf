# Compare the package with isoband, base R and direct calculations on random
# surfaces with ties, gaps and different units. The README has an overview.

agrees <- function(s, method, lines, region, ..., tolerance = 1e-6) {
  path <- path_edges(contour_surface(s, method, ...))
  rings <- ring_edges(contour_surface(s, method, band = TRUE, ...))
  same_lines(path, lines, tolerance) && same_region(rings, region, tolerance)
}

# The same if `curve` gives the edges of the contour at any level.
follows <- function(s, method, curve, ...) {
  agrees(s, method, curve(s$low), reference_region(s, curve = curve), ...)
}

test_that("searching every cell gives the lines and regions of isoband", {
  expect_equal(failures(function() {
    s <- random_surface(2^sample(3, 1))
    lines <- path_edges(isoband_surface(s))
    region <- ring_edges(isoband_surface(s, band = TRUE))
    agrees(s, "quadtree", lines, region) && agrees(s, "trace", lines, region)
  }), integer())
})

test_that("a coarse search returns whole components of the isoband result", {
  # Open paths end where an odd number of edges meet.
  ends <- function(e) {
    points <- table(c(paste(e[, 1], e[, 2]), paste(e[, 3], e[, 4])))
    names(points)[points %% 2 == 1]
  }
  expect_equal(failures(function() {
    s <- random_surface(2^sample(4, 1), ties = FALSE)
    lines <- path_edges(isoband_surface(s))
    region <- ring_edges(isoband_surface(s, band = TRUE))
    # Without gaps, opposite signs at the ends of a window side guarantee
    # at least one seed there. A subset check alone accepts an empty path.
    n <- nrow(s$z) - 1
    corners <- s$z[c(1, n + 1), c(1, n + 1)] >= s$low
    seeded <- c(corners[, 1] != corners[, 2], corners[1, ] != corners[2, ])
    all(vapply(c("quadtree", "trace"), function(method) {
      path <- align(path_edges(contour_surface(s, method, min_depth = 0)), lines)
      rings <- ring_edges(contour_surface(s, method, band = TRUE, min_depth = 0))
      rings <- edge_counts(align(rings, region), directed = TRUE)
      if (!anyNA(s$z)) {
        reached <- c(c(0, n) %in% path[, c(1, 3)], c(0, n) %in% path[, c(2, 4)])
        if (any(seeded & !reached) || (any(seeded) && !length(rings))) return(FALSE)
      }
      all(names(edge_counts(path)) %in% names(edge_counts(lines))) &&
        all(ends(path) %in% ends(lines)) &&
        identical(rings, edge_counts(region, directed = TRUE)[names(rings)])
    }, logical(1)))
  }), integer())
})

test_that("a Lipschitz bound finds every crossing isoband sees on the full grid", {
  expect_equal(failures(function() {
    # The distance to the nearest of three disks changes at most at unit rate.
    n <- 2^sample(3:5, 1)
    x0 <- runif(3, 0, n)
    y0 <- runif(3, 0, n)
    r <- runif(3, 0, n / 8)
    f <- function(x, y) {
      do.call(pmin, lapply(1:3, function(i) sqrt((x - x0[i])^2 + (y - y0[i])^2) - r[i]))
    }
    full <- isoband::isolines(0:n, 0:n, t(outer(0:n, 0:n, f)), 0)[[1]]
    found <- isolines_f(f, c(0, n), c(0, n), min_depth = 0, max_depth = log2(n),
                        lipschitz = 1)[[1]]
    same_lines(path_edges(found), path_edges(full))
  }), integer())
})

test_that("isoband groups the rings into polygons of the same area", {
  expect_equal(failures(function() {
    s <- random_surface(2^sample(3, 1), ties = FALSE)
    all(vapply(c("quadtree", "trace", "triangles", "surface_nets"), function(method) {
      band <- contour_surface(s, method, band = TRUE)
      # The first ring of a polygon is its boundary and the others are holes.
      polygons <- isoband::iso_to_sfg(structure(list(band), class = c("isobands", "iso")))
      areas <- unlist(lapply(polygons[[1]], function(rings) {
        area <- vapply(rings, function(p) {
          abs(signed_ring_areas(list(x = p[, 1], y = p[, 2], id = rep(1, nrow(p)))))
        }, numeric(1))
        c(area[1], -area[-1])
      }))
      isTRUE(all.equal(sum(areas), sum(signed_ring_areas(band))))
    }, logical(1)))
  }), integer())
})

test_that("base R draws the same asymptotic and triangular contours", {
  expect_equal(failures(function() {
    s <- random_surface(sample(8, 1), sample(8, 1), ties = FALSE)
    square <- contour_surface(s, "grid", decider = "asymptotic")
    same_lines(path_edges(square), base_lines(s, "asymptotic")) &&
      same_lines(path_edges(contour_surface(s, "triangles")), base_lines(s, "triangles"))
  }), integer())
})

test_that("contourpy and matplotlib find the same lines and regions in Python", {
  skip_if(Sys.getenv("ISOBANDF_PYTHON") == "", "ISOBANDF_PYTHON is not set")
  surfaces <- lapply(seeds(), function(seed) {
    set.seed(seed)
    random_surface(2^sample(3, 1))
  })
  same <- mapply(function(s, edges) {
    agrees(s, "quadtree", edges[[1]], edges[[2]]) &&
      agrees(s, "triangles", edges[[3]], edges[[4]])
  }, surfaces, python_edges(surfaces))
  expect_equal(seeds()[!same], integer())
})

test_that("contouring one cell at a time gives the same lines and regions", {
  # Check the calculation against isoband before relying on it.
  expect_equal(failures(function() {
    s <- random_surface(sample(8, 1), sample(8, 1))
    same_lines(path_edges(isoband_surface(s)), reference_lines(s)) &&
      same_region(ring_edges(isoband_surface(s, band = TRUE)), reference_region(s))
  }), integer())

  compare <- function(rule, method, ...) {
    expect_equal(failures(function() {
      s <- random_surface(sample(8, 1), sample(8, 1))
      agrees(s, method, reference_lines(s, rule), reference_region(s, rule), ...)
    }), integer(), info = rule)
  }
  # Bisection leaves the crossings of a bilinear surface in place but makes
  # "grid" use the C++ engine instead of isoband.
  compare("mean", "grid", refine = 2)
  compare("asymptotic", "grid", decider = "asymptotic")
  compare("triangles", "triangles")
})

test_that("surface nets join the midpoints of the marching squares chords", {
  expect_equal(failures(function() {
    s <- random_surface(2^sample(3, 1), ties = FALSE)
    follows(s, "surface_nets", function(level) {
      dual_edges(reference_lines(s, level = level))
    })
  }), integer())
})

test_that("dual contouring moves those midpoints to where the tangents meet", {
  compare <- function(surface) {
    expect_equal(failures(function() {
      s <- surface(2^sample(3, 1))
      follows(s, "dual", function(level) tangent_edges(s, level), tolerance = 1e-5)
    }), integer())
  }
  compare(function(n) random_surface(n, ties = FALSE))
  # The contours of one bilinear function are smooth and here often almost
  # straight, which tests the cutoff for nearly parallel tangents.
  compare(function(n) {
    k <- rnorm(3) * c(1, 1, 10^-runif(1, 0, 4))
    height <- function(x, y) k[1] * x + k[2] * y + k[3] * x * y
    as_surface(outer(0:n, 0:n, height), height(runif(1, 0, n), runif(1, 0, n)))
  })
})

test_that("projection splits chords where their bisectors cross the level", {
  expect_equal(failures(function() {
    s <- random_surface(2^sample(3, 1), ties = FALSE)
    depth <- sample(2, 1)
    follows(s, "project", function(level) projected_edges(s, level, depth),
            project_depth = depth)
  }), integer())
})
