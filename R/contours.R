#' Contour a function on a rectangular domain
#'
#' `isolines_f()` traces the boundaries between `f < level` and `f >= level`.
#' `isobands_f()` constructs polygons for `levels_low <= f < levels_high`.
#' The results work directly with the rendering and conversion functions
#' in the isoband package.
#'
#' @param f A deterministic function, by default a vectorized `function(x, y)`.
#'   Return one numeric or logical value per location, or a constant.
#'   Non-finite values mask cells touching those samples.
#' @param xlim,ylim Increasing pairs of finite numbers giving the bounds of
#'   the rectangle.
#' @param levels Numeric vector of contour heights. Defaults to the zero set.
#' @param levels_low,levels_high Numeric vectors of band endpoints. A single
#'   endpoint is recycled and reversed pairs are swapped. Use `-Inf` or `Inf`
#'   for an unbounded interval. Equal endpoints give an empty band.
#' @param ... Extra arguments passed to `f`. Specify all controls after
#'   `...` by name.
#' @param method Sampling and reconstruction strategy. See Details.
#' @param min_depth,max_depth Initial and final subdivision depths for the
#'   adaptive methods, between 0 and 20. At depth `d` each axis has `2^d` intervals.
#'   By default search a 16 by 16 mesh and resolve crossings at 256 by 256.
#' @param n Number of sample points per axis for `"grid"` or `"triangles"`.
#'   Supply a single integer or `c(nx, ny)`.
#' @param refine Number of additional bisections of each crossed edge
#'   before linear interpolation, from 0 to 52. The default (`NULL`) uses
#'   8 for `"dual"` and `"project"` and 0 otherwise. A non-finite midpoint
#'   during refinement raises an error.
#' @param lipschitz Optional nonnegative Euclidean Lipschitz bound for
#'   `f` on the window. Quadtree searches use this to explore cells that
#'   might contain a level even if all corners are on the same side.
#'   Valid for `"quadtree"`, `"dual"`, `"surface_nets"` and `"project"`.
#' @param project_depth Maximum rounds of midpoint projection for
#'   `"project"`, between 0 and 8. Each round can double the segment count.
#' @param decider How to connect four crossings of a square. `"mean"` uses
#'   the mean corner value. `"asymptotic"` uses the bilinear saddle value.
#'   Both connect the high corners in a tie. Triangles have no ambiguity.
#' @param input How to call `f`. `"xy"` supplies two vectors. `"scalar"`
#'   supplies two numbers per call. `"point"` supplies a length-two vector
#'   `c(x, y)` per call. `"data.frame"` supplies one data frame with columns
#'   `x` and `y` per batch.
#' @param track If `TRUE`, attach a log accessible with [evaluations()].
#'
#' @details
#' * `"quadtree"` splits cells whose corners straddle a requested level or
#'   a missing-value boundary. It then follows crossings into neighboring
#'   cells to close gaps that the coarse samples could not reveal.
#' * `"trace"` bisects straddling edges of the initial mesh, then walks
#'   from those seeds to adjacent cells at the final resolution. This can
#'   save evaluations at the cost of more calls to a vectorized function.
#' * `"grid"` evaluates a regular lattice. With `refine = 0` and
#'   `decider = "mean"` it normally calls [isoband::isolines()] or
#'   [isoband::isobands()]. If arithmetic could overflow, rounding could
#'   change a saddle decision, or a mask could pinch a ring, isobandf
#'   traces the same samples itself. Path order and IDs may then differ.
#' * `"triangles"` uses a regular lattice with alternating diagonals and
#'   linearly interpolates within each triangle.
#' * `"surface_nets"` joins the mean crossing positions of neighboring
#'   cells. Each branch of a saddle gets its own vertex.
#' * `"dual"` uses dual contouring. It estimates normals by finite
#'   differences and intersects the two tangent lines in each crossed
#'   cell. It uses the surface-net point for nearly parallel tangents,
#'   out-of-cell fits, missing normals and saddle branches.
#' * `"project"` predicts points at chord midpoints and corrects them
#'   toward the level along the chord normal, staying inside each cell.
#'
#' The last three methods use the quadtree for discovery. Adaptive methods
#' use marching squares for connectivity. For bands they sample the outer
#' strip of cells to clip polygons to the window.
#'
#' No finite sampling scheme can detect every component of an arbitrary
#' function. Increase `min_depth` to find small or closely spaced
#' components, `max_depth` to improve the path resolution, and `refine` to
#' locate individual crossings more accurately. Tangencies without a sign
#' change can be missed. All requested levels share one cache.
#'
#' If samples equal a level exactly, as on a plateau, rings may touch.
#' [isoband::iso_to_sfg()] can then stop with an error or return invalid
#' polygons. Lowering both endpoints slightly can help if the application
#' permits it. With `"dual"` and `"project"`, the edges of a thin band can
#' also cross. If valid polygons are essential, try `"quadtree"`, increase
#' `max_depth` and check the resulting polygons.
#'
#' @returns An `isolines` or `isobands` object inheriting from `iso`.
#'   Each requested level or interval has a named list entry with numeric
#'   `x`, `y` and integer `id` vectors. Each ID identifies one path or ring.
#'   A closed line repeats its initial point. Polygon rings close implicitly.
#'   With `track = TRUE` the object also has an `evaluations` attribute.
#' @seealso [evaluations()], [isoband::iso_to_sfg()], [isoband::isolines_grob()],
#'   [isoband::isobands_grob()]
#' @examples
#' f <- function(x, y) x^2 + y^2
#' lim <- c(-2, 2)
#' lines <- isolines_f(f, lim, lim, c(0.5, 1), track = TRUE)
#' head(evaluations(lines))
#' rings <- isobands_f(f, lim, lim, 0.5, 1, method = "trace")
#' lengths(isoband::iso_to_sfg(rings))
#'
#' # A function of a single point
#' circle <- function(v) sum(v^2) - 1
#' path <- isolines_f(circle, lim, lim, input = "point", max_depth = 5)
#' @export
isolines_f <- function(f, xlim, ylim, levels = 0, ...,
                       method = c("quadtree", "trace", "grid", "triangles",
                                  "dual", "surface_nets", "project"),
                       min_depth = min(4L, max_depth), max_depth = 8L,
                       n = 257L, refine = NULL, lipschitz = NULL,
                       project_depth = 2L, decider = c("mean", "asymptotic"),
                       input = c("xy", "scalar", "point", "data.frame"),
                       track = FALSE) {
  levels <- check_levels(levels, "levels")
  evaluator <- make_evaluator(f = f, input = match.arg(input), track = track, ...)
  contours(evaluator, xlim, ylim, levels, NULL, match.arg(method),
           min_depth, max_depth, n, refine, track, lipschitz, project_depth,
           match.arg(decider))
}

#' @rdname isolines_f
#' @export
isobands_f <- function(f, xlim, ylim, levels_low, levels_high, ...,
                       method = c("quadtree", "trace", "grid", "triangles",
                                  "dual", "surface_nets", "project"),
                       min_depth = min(4L, max_depth), max_depth = 8L,
                       n = 257L, refine = NULL, lipschitz = NULL,
                       project_depth = 2L, decider = c("mean", "asymptotic"),
                       input = c("xy", "scalar", "point", "data.frame"),
                       track = FALSE) {
  low <- check_levels(levels_low, "levels_low")
  high <- check_levels(levels_high, "levels_high")
  if (length(low) != length(high) && min(length(low), length(high)) != 1L) {
    stop("Band endpoints must have equal lengths or one must be a scalar.",
         call. = FALSE)
  }
  evaluator <- make_evaluator(f = f, input = match.arg(input), track = track, ...)
  contours(evaluator, xlim, ylim, pmin(low, high), pmax(low, high),
           match.arg(method), min_depth, max_depth, n, refine, track,
           lipschitz, project_depth, match.arg(decider))
}

contours <- function(evaluator, xlim, ylim, low, high, method,
                     min_depth, max_depth, n, refine, track, lipschitz,
                     project_depth, decider) {
  if (!is.logical(track) || length(track) != 1L || is.na(track)) {
    stop("`track` must be TRUE or FALSE.", call. = FALSE)
  }
  if (is.null(refine)) refine <- if (method %in% c("dual", "project")) 8L else 0L
  refine <- check_count(refine, "refine", 0, 52)
  project_depth <- check_count(project_depth, "project_depth", 0, 8)
  if (is.null(lipschitz)) {
    lipschitz <- 0
  } else if (!is.numeric(lipschitz) || length(lipschitz) != 1L ||
             !is.finite(lipschitz) || lipschitz < 0) {
    stop("`lipschitz` must be one nonnegative finite number.", call. = FALSE)
  } else if (method %in% c("trace", "grid", "triangles")) {
    stop("`lipschitz` requires a quadtree search.", call. = FALSE)
  }
  adaptive <- !method %in% c("grid", "triangles")
  if (adaptive) {
    max_depth <- check_count(max_depth, "max_depth", 0, 20)
    min_depth <- check_count(min_depth, "min_depth", 0, max_depth)
    n <- rep(2^max_depth + 1, 2)
    initial <- (2^min_depth + 1)^2
  } else {
    if (!is.numeric(n) || !length(n) %in% 1:2 || any(!is.finite(n)) ||
        any(n < 2 | n != floor(n))) {
      stop("`n` must be one or two integers of at least 2.", call. = FALSE)
    }
    n <- rep_len(n, 2)
    initial <- prod(n)
    min_depth <- max_depth <- 0L
  }
  if (initial > .Machine$integer.max) {
    stop("Too many initial sample locations. Reduce the resolution.", call. = FALSE)
  }
  x <- make_axis(xlim, n[1], "xlim")
  y <- make_axis(ylim, n[2], "ylim")
  bands <- !is.null(high)
  run_mesh <- function(evaluate) {
    contours_cpp(evaluate, x, y, low, as.double(high),
                 method, min_depth, max_depth, refine,
                 as.double(lipschitz), project_depth, decider == "asymptotic")
  }
  if (!length(low)) {
    out <- list()
  } else if (method == "grid" && refine == 0L && decider == "mean") {
    z <- evaluator$eval(rep(x, each = length(y)), rep(y, times = length(x)),
                        "grid", NA_integer_)
    dim(z) <- c(length(y), length(x))
    if (grid_needs_mesh_cpp(z, low, as.double(high))) {
      # The native mesh visits the same grid in a different order.
      # Reuse the samples without calling f or logging them again.
      out <- run_mesh(function(xx, yy, ...) z[cbind(match(yy, y), match(xx, x))])
    } else if (bands) {
      out <- isoband::isobands(x, y, z, low, high)
      # isoband can return rings of zero area for an empty interval.
      out[low == high] <- list(list(x = double(), y = double(), id = integer()))
    } else {
      out <- isoband::isolines(x, y, z, low)
    }
  } else {
    out <- run_mesh(evaluator$eval)
  }
  labels <- if (bands && length(low)) paste0(low, ":", high) else low
  out <- structure(out, names = labels,
                   class = c(if (bands) "isobands" else "isolines", "iso"))
  if (track) attr(out, "evaluations") <- evaluator$log()
  out
}

make_axis <- function(lim, n, name) {
  if (!is.numeric(lim) || length(lim) != 2L || any(!is.finite(lim)) ||
      lim[1] >= lim[2] || !is.finite(diff(as.double(lim)))) {
    stop("`", name, "` must contain two increasing finite bounds.", call. = FALSE)
  }
  axis <- as.double(seq(lim[1], lim[2], length.out = n))
  if (anyDuplicated(axis)) {
    stop("Resolution exceeds floating point precision for `", name, "`.",
         call. = FALSE)
  }
  axis
}

check_count <- function(x, name, lower, upper) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < lower || x > upper) {
    stop("`", name, "` must be an integer between ", lower, " and ", upper, ".",
         call. = FALSE)
  }
  as.integer(x)
}

check_levels <- function(x, name) {
  if (!is.numeric(x) || !is.null(dim(x)) || anyNA(x)) {
    stop("`", name, "` must be a numeric vector without missing values.",
         call. = FALSE)
  }
  structure(as.double(x), names = names(x))
}

#' Retrieve the function evaluations from a contour search
#'
#' @param x An object returned by [isolines_f()] or [isobands_f()].
#' @returns A data frame in evaluation order, or `NULL` if tracking was off.
#'   `order` counts locations. `batch` identifies the call to `f` and rows
#'   within a batch follow argument order. `x`, `y` and `value` give the
#'   input and result. `stage` is one of `discover`, `subdivide`, `bisect`,
#'   `trace`, `grid`, `refine`, `normal` or `project`. `depth` is the mesh depth or
#'   `NA` for a regular grid, edge refinement, normals or projection.
#' @examples
#' z <- isolines_f(function(x, y) x - y, 0:1, 0:1, track = TRUE)
#' table(evaluations(z)$stage)
#' @export
evaluations <- function(x) {
  attr(x, "evaluations", exact = TRUE)
}
