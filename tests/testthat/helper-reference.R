# References for the randomized comparisons in test-reference.R. Apart from
# contour_surface(), nothing here calls the package.

# Set ISOBANDF_SEEDS to an expression such as 1:5000 to try more surfaces, or
# to one seed to repeat a failure.
seeds <- function() eval(str2lang(Sys.getenv("ISOBANDF_SEEDS", "1:40")))

# Seeds for which `agrees()` is not TRUE.
failures <- function(agrees) {
  Filter(function(seed) {
    set.seed(seed)
    !isTRUE(try(agrees(), silent = TRUE))
  }, seeds())
}

# --- Surfaces ---------------------------------------------------------------

# Random heights at the corners of unit cells and two levels to contour. Ties
# give plateaus and corners that lie exactly on a level. Otherwise move any
# corner that is almost on one, where rounding could decide the outcome.
random_surface <- function(nx, ny = nx, ties = runif(1) < 0.5,
                           gaps = runif(1) < 0.4) {
  n <- (nx + 1) * (ny + 1)
  if (ties) {
    low <- sample(c(-1, 0, 0.5), 1)
    z <- as.double(sample(-2:2, n, replace = TRUE))
  } else {
    low <- rnorm(1, 0, 0.5)
    z <- rnorm(n)
    near <- pmin(abs(z - low), abs(z - low - 1)) < 0.01
    z[near] <- z[near] + 0.02
  }
  if (gaps) z[sample(n, ceiling(n / 12))] <- NA
  as_surface(matrix(z, nx + 1), low)
}

# Interpolate bilinearly inside each cell, with z[i + 1, j + 1] at (i, j).
# The window has a random origin and random units. Both are exact in binary,
# so the corners keep their exact heights. At the default depth the years
# 1990 to 2020 also lie nearly 20,000 cells from zero.
as_surface <- function(z, low) {
  origin <- sample(c(0, -97, 20000), 2)
  unit <- 2^sample(c(-9, 0, 13), 2)
  f <- function(x, y) {
    x <- x / unit[1] - origin[1]
    y <- y / unit[2] - origin[2]
    i <- pmin(floor(x), nrow(z) - 2)
    j <- pmin(floor(y), ncol(z) - 2)
    x <- x - i
    y <- y - j
    # Ignore a missing corner that has no weight.
    corner <- function(a, b, w) ifelse(w == 0, 0, w * z[cbind(i + a, j + b) + 1])
    corner(0, 0, (1 - x) * (1 - y)) + corner(1, 0, x * (1 - y)) +
      corner(1, 1, x * y) + corner(0, 1, (1 - x) * y)
  }
  list(z = z, f = f, origin = origin, unit = unit, low = low, high = low + 1)
}

# Trace the lower level or fill the band with the package. Return lattice
# coordinates. Adaptive methods search every cell by default.
contour_surface <- function(s, method, band = FALSE,
                            min_depth = log2(nrow(s$z) - 1), ...) {
  contour <- function(f, ...) {
    f(s$f, s$unit[1] * (s$origin[1] + c(0, nrow(s$z) - 1)),
      s$unit[2] * (s$origin[2] + c(0, ncol(s$z) - 1)), s$low, ...,
      method = method, n = dim(s$z), min_depth = min_depth,
      max_depth = log2(nrow(s$z) - 1))[[1]]
  }
  p <- if (band) contour(isobands_f, s$high, ...) else contour(isolines_f, ...)
  p$x <- p$x / s$unit[1] - s$origin[1]
  p$y <- p$y / s$unit[2] - s$origin[2]
  p
}

# The same from isoband, which expects y in rows.
isoband_surface <- function(s, band = FALSE) {
  x <- seq_len(nrow(s$z)) - 1
  y <- seq_len(ncol(s$z)) - 1
  if (band) isoband::isobands(x, y, t(s$z), s$low, s$high)[[1]] else
    isoband::isolines(x, y, t(s$z), s$low)[[1]]
}

# The edges of the lower level and the region for each surface, on squares
# from contourpy and then on triangles from matplotlib.
python_edges <- function(surfaces) {
  files <- tempfile(c("surfaces", "edges"))
  on.exit(unlink(files))
  writeLines(vapply(surfaces, function(s) {
    z <- ifelse(is.na(s$z), NaN, s$z)
    paste(sprintf("%.17g", c(dim(z), s$low, s$high, z)), collapse = " ")
  }, character(1)), files[1])
  script <- testthat::test_path("reference.py")
  if (system2(Sys.getenv("ISOBANDF_PYTHON"), shQuote(c(script, files))) != 0) {
    stop("Python could not contour the surfaces.")
  }
  edges <- lapply(strsplit(readLines(files[2]), " "), function(x) {
    matrix(as.numeric(x), ncol = 4, byrow = TRUE)
  })
  split(edges, rep(seq_along(surfaces), each = 4))
}

# --- Comparisons ------------------------------------------------------------

# Each row of these matrices is an edge x1, y1, x2, y2.
path_edges <- function(p) {
  paths <- split(seq_along(p$id), p$id)
  cbind(p$x, p$y)[unlist(lapply(paths, function(i) i[-length(i)])), , drop = FALSE] |>
    cbind(cbind(p$x, p$y)[unlist(lapply(paths, function(i) i[-1])), , drop = FALSE])
}

ring_edges <- function(p) {
  last <- which(!duplicated(p$id, fromLast = TRUE))
  first <- which(!duplicated(p$id))
  after <- seq_along(p$id) + 1L
  after[last] <- first
  cbind(p$x, p$y, p$x[after], p$y[after])
}

# Two sets of lines agree if they contain the same edges, up to rounding.
same_lines <- function(a, b, ...) {
  identical(edge_counts(align(a, b, ...)), edge_counts(align(b, b, ...)))
}

# Two sets of rings enclose the same region with the same orientation if
# their directed edges agree after each edge cancels its reverse.
same_region <- function(a, b, ...) {
  identical(edge_counts(align(a, b, ...), TRUE), edge_counts(align(b, b, ...), TRUE))
}

edge_counts <- function(e, directed = FALSE) {
  from <- paste(e[, 1], e[, 2])
  to <- paste(e[, 3], e[, 4])
  forward <- from < to
  step <- if (directed) ifelse(forward, 1, -1) else rep(1, length(from))
  edge <- ifelse(forward, paste(from, to), paste(to, from))
  count <- vapply(split(step[from != to], edge[from != to]), sum, numeric(1))
  count[count != 0]
}

# Replace each coordinate by the closest one in `target` if that is within
# rounding error, so that equal points have equal labels. Give coordinates in
# `target` that nearly coincide one label. Otherwise rounding could decide
# which of them is closest.
align <- function(e, target, tolerance = 1e-6) {
  for (axis in list(c(1, 3), c(2, 4))) {
    x <- sort(target[, axis])
    if (!length(x)) next
    gap <- which(diff(x) > tolerance / 10)
    group <- findInterval(e[, axis], (x[gap] + x[gap + 1]) / 2) + 1
    closest <- x[c(1, gap + 1)][group]
    near <- abs(e[, axis] - closest) < tolerance
    e[, axis] <- ifelse(near, closest, e[, axis])
  }
  e
}

# --- One cell at a time -----------------------------------------------------

# Apply `f` to the corners of each cell or triangle in counterclockwise
# order, skipping cells with a missing corner. `rule` is "triangles" or the
# decider for squares with four crossings.
each_cell <- function(z, rule, f) {
  out <- list(matrix(0, 0, 4))
  for (i in seq_len(nrow(z) - 1)) {
    for (j in seq_len(ncol(z) - 1)) {
      at <- cbind(i + c(0, 1, 1, 0), j + c(0, 0, 1, 1))
      if (anyNA(z[at])) next
      parts <- if (rule != "triangles") {
        list(1:4)
      } else if ((i + j) %% 2 == 0) {
        list(1:3, c(3, 4, 1))
      } else {
        list(2:4, c(4, 1, 2))
      }
      for (k in parts) {
        out[[length(out) + 1]] <- f(at[k, 1] - 1, at[k, 2] - 1, z[at[k, ]])
      }
    }
  }
  do.call(rbind, out)
}

# Where each side of a cell crosses a level. Interpolate from the low end so
# that both cells sharing a side get the same numbers.
crossings <- function(x, y, z, level) {
  k <- seq_along(z)
  j <- k %% length(z) + 1
  a <- ifelse(z < level, k, j)
  b <- ifelse(z < level, j, k)
  t <- (level - z[a]) / (z[b] - z[a])
  cbind(x[a] + t * (x[b] - x[a]), y[a] + t * (y[b] - y[a]))
}

# Marching squares and marching triangles. Each row is a chord across a cell
# with the high side on its left.
reference_lines <- function(s, rule = "mean", level = s$low) {
  each_cell(s$z, rule, function(x, y, z) {
    high <- z >= level
    after <- high[seq_along(z) %% length(z) + 1]
    leave <- which(high & !after)
    enter <- which(!high & after)
    if (length(leave) == 2) {
      center <- if (rule == "mean") mean(z) else
        (z[1] * z[3] - z[2] * z[4]) / (z[1] + z[3] - z[2] - z[4])
      # If the high corners are connected, each chord cuts off a low corner.
      enter <- if (center >= level) leave %% 4 + 1 else (leave + 2) %% 4 + 1
    }
    p <- crossings(x, y, z, level)
    cbind(p[leave, , drop = FALSE], p[enter, , drop = FALSE])
  })
}

# Edges around low <= z < high: the part of each cell's sides inside the
# band, then the curve at each level, which consists of chords by default.
# In same_region() a side between two cells cancels.
reference_region <- function(s, rule = "mean",
                             curve = function(level) reference_lines(s, rule, level)) {
  sides <- each_cell(s$z, rule, function(x, y, z) {
    k <- seq_along(z)
    j <- k %% length(z) + 1
    end <- function(v) {
      p <- crossings(x, y, z, ifelse(z[v] < s$low, s$low, s$high))
      inside <- z[v] >= s$low & z[v] < s$high
      p[inside, ] <- cbind(x[v], y[v])[inside, ]
      p
    }
    touches <- pmax(z, z[j]) >= s$low & pmin(z, z[j]) < s$high
    cbind(end(k), end(j))[touches, , drop = FALSE]
  })
  rbind(sides, curve(s$low), curve(s$high)[, c(3, 4, 1, 2), drop = FALSE])
}

# The contour of each cell or triangle from the C code in base R, which
# treats a cell with one missing corner as a triangle.
base_lines <- function(s, rule) {
  each_cell(s$z, rule, function(x, y, z) {
    if (s$low < min(z) || s$low > max(z)) return(NULL)
    cell <- matrix(NA_real_, 2, 2)
    cell[cbind(x - min(x), y - min(y)) + 1] <- z
    lines <- grDevices::contourLines(min(x) + 0:1, min(y) + 0:1, cell, levels = s$low)
    do.call(rbind, lapply(lines, function(p) {
      path_edges(list(x = p$x, y = p$y, id = rep(1, length(p$x))))
    }))
  })
}

# --- Other vertices ---------------------------------------------------------

# Give each chord one vertex, its midpoint by default, and join the vertices
# on both sides of every crossing. A path ends at a crossing with one chord.
dual_edges <- function(chords, vertices = chord_cells(chords)$middle) {
  start <- paste(chords[, 1], chords[, 2])
  end <- paste(chords[, 3], chords[, 4])
  crossing <- c(start, end)
  points <- rbind(chords[, 1:2], chords[, 3:4])[!duplicated(crossing), , drop = FALSE]
  neighbor <- function(ends) {
    chord <- match(unique(crossing), ends)
    points[!is.na(chord), ] <- vertices[chord[!is.na(chord)], ]
    points
  }
  cbind(neighbor(end), neighbor(start))
}

# The midpoint of each chord, its cell and whether the cell has two chords.
chord_cells <- function(chords) {
  middle <- (chords[, 1:2, drop = FALSE] + chords[, 3:4, drop = FALSE]) / 2
  corner <- floor(middle)
  list(middle = middle, corner = corner,
       saddle = duplicated(corner) | duplicated(corner, fromLast = TRUE))
}

# Move each vertex to where the tangents at the ends of its chord meet. Keep
# the midpoint if they meet outside the cell or are nearly parallel, if a
# slope is missing or if the cell has two chords.
tangent_edges <- function(s, level) {
  chords <- reference_lines(s, level = level)
  cells <- chord_cells(chords)
  vertices <- cells$middle
  for (i in which(!cells$saddle)) {
    ends <- rbind(chords[i, 1:2], chords[i, 3:4])
    normals <- rbind(slope(s$z, ends[1, ]), slope(s$z, ends[2, ]))
    normals <- normals / sqrt(rowSums(normals^2))
    sine <- normals[1, 1] * normals[2, 2] - normals[1, 2] * normals[2, 1]
    if (is.na(sine) || abs(sine) < 1e-5) next
    p <- solve(normals, rowSums(normals * ends))
    inside <- p >= cells$corner[i, ] & p <= cells$corner[i, ] + 1
    if (all(inside)) vertices[i, ] <- p
  }
  dual_edges(chords, vertices)
}

# A difference centered on the side of a cell averages the slopes of the
# cells on both sides. The edge of the window has a cell on one side only.
slope <- function(z, p) {
  cells <- unique(rbind(pmax(ceiling(p) - 1, 0), pmin(floor(p), dim(z) - 2)))
  rowMeans(apply(cells, 1, function(cell) {
    corners <- z[cell[1] + 1:2, cell[2] + 1:2]
    t <- p - cell
    c(sum(c(1 - t[2], t[2]) * (corners[2, ] - corners[1, ])),
      sum(c(1 - t[1], t[1]) * (corners[, 2] - corners[, 1])))
  }))
}

# Split each chord where the level crosses its perpendicular bisector, then
# split the halves until there have been `depth` rounds. Look within the cell
# and a quarter of the chord's length. Keep the chord if its cell has two, if
# its midpoint is on the level already or if the heights along that line do
# not bracket the level in order. Work in the units of the window because
# they decide what is perpendicular.
projected_edges <- function(s, level, depth) {
  chords <- reference_lines(s, level = level)
  cells <- chord_cells(chords)
  window <- function(p) (p + s$origin) * s$unit
  halve <- function(chord, corner, depth) {
    a <- window(chord[1:2])
    b <- window(chord[3:4])
    middle <- (a + b) / 2
    normal <- c(a[2] - b[2], b[1] - a[1])
    height <- function(t) {
      s$f(middle[1] + t * normal[1], middle[2] + t * normal[2]) - level
    }
    reach <- function(direction) {
      side <- window(corner + (direction > 0))
      min(0.25, ((side - middle) / direction)[direction != 0]) * (1 - 1e-12)
    }
    span <- c(-reach(-normal), reach(normal))
    z <- c(height(span[1]), height(0), height(span[2]))
    if (depth == 0 || prod(range(z)) >= 0 || prod(diff(z)) <= 0 ||
        abs(z[2]) < 1e-9 * diff(range(z))) return(chord)
    t <- uniroot(height, span, tol = 1e-15)$root
    p <- (middle + t * normal) / s$unit - s$origin
    rbind(halve(c(chord[1:2], p), corner, depth - 1),
          halve(c(p, chord[3:4]), corner, depth - 1))
  }
  pieces <- lapply(which(!cells$saddle), function(i) {
    halve(chords[i, ], cells$corner[i, ], depth)
  })
  rbind(chords[cells$saddle, , drop = FALSE], do.call(rbind, pieces))
}
