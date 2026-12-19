#' Test curves with known singularities
#'
#' Compare contour methods on eight zero sets in the square
#' \eqn{[-1, 1]^2}. The function and its gradient vanish at the marked
#' point in each example. Shift that point to study the effect of its
#' position relative to sampling rows and columns.
#'
#' @param offset Coordinates of the singularity. Both must lie between
#'   `-1/8` and `1/8` so that all examples fit the same window without
#'   clipping the loops or changing the sides where open paths end.
#' @returns A named list of cases. Each contains a `title`, a vectorized
#'   function `f(x, y)`, `xlim`, `ylim`, `level` (zero), `singularity` (the
#'   supplied coordinates), and `reference` (a list of `x`, `y` and `id`
#'   vectors like one level of [isolines_f()]). Reference vertices are
#'   sampled from exact parametrizations. Their IDs follow smooth branches
#'   through crossings. A contour method can pair the branches differently
#'   when tracing boundaries between positive and negative regions.
#' @details
#' Write `u` and `v` for the coordinates relative to the singularity.
#'
#' * `cusp` and `higher_cusp` have `4 v^2 = u^3` and `4 v^2 = u^5`.
#' * `tacnode` consists of two tangent parabolas, `v = +/- u^2 / 2`.
#' * `crossing` consists of the two coordinate axes.
#' * `oblique` has two lines of slopes `1/2` and `-1/4`.
#' * `triple` has a vertical line and two lines of slopes `+/- 1/2`.
#' * `eight` is a figure eight with `v^2 = u^2 (1 - (u / 0.75)^2)`.
#' * `circles` consists of two externally tangent circles of radius `3/8`.
#'
#' @seealso [isolines_f()], [isobands_f()], `vignette("singularities")`
#' @examples
#' case <- singular_contours(c(0, 1/32))$cusp
#' path <- isolines_f(case$f, case$xlim, case$ylim, case$level,
#'                    method = "dual", max_depth = 5)[[1]]
#' min(path$x) - case$singularity[1]
#' @export
singular_contours <- function(offset = c(0, 0)) {
  if (!is.numeric(offset) || length(offset) != 2L ||
      any(!is.finite(offset)) || any(abs(offset) > 1/8)) {
    stop("`offset` must contain two coordinates in [-1/8, 1/8].", call. = FALSE)
  }
  offset <- as.double(offset)
  a <- offset[1]
  b <- offset[2]
  lim <- c(-1, 1)

  # Each two-column matrix is one continuous parametrized path.
  case <- function(title, field, ...) {
    paths <- list(...)
    xy <- do.call(rbind, paths)
    ref <- list(x = xy[, 1] + a, y = xy[, 2] + b,
                id = rep(seq_along(paths), vapply(paths, nrow, integer(1))))
    list(title = title, f = function(x, y) field(x - a, y - b),
         xlim = lim, ylim = lim, level = 0, singularity = offset,
         reference = ref)
  }

  # Include the singular point even when it lies between mesh vertices.
  s <- seq(-1, 1, length.out = 513)
  u <- s - a * abs(s)
  v <- s - b * abs(s)
  t <- s * sqrt(1 - a)
  r <- s^2 * (1 - a)
  loop <- 0.75 * sinpi(s)
  cx <- 0.375 * (1 + cospi(s))
  cy <- 0.375 * sinpi(s)

  list(
    cusp = case("Cusp", function(u, v) v^2 - u^3 / 4,
                cbind(r, r * t / 2)),
    higher_cusp = case("Higher cusp", function(u, v) v^2 - u^5 / 4,
                       cbind(r, r^2 * t / 2)),
    tacnode = case("Tacnode", function(u, v) v^2 - u^4 / 4,
                   cbind(u, u^2 / 2), cbind(u, -u^2 / 2)),
    crossing = case("Axis crossing", function(u, v) u * v,
                    cbind(u, 0), cbind(0, v)),
    oblique = case("Oblique crossing", function(u, v) (v - u / 2) * (v + u / 4),
                   cbind(u, u / 2), cbind(u, -u / 4)),
    triple = case("Triple point", function(u, v) u * (v - u / 2) * (v + u / 2),
                  cbind(0, v), cbind(u, u / 2), cbind(u, -u / 2)),
    eight = case("Figure eight", function(u, v) v^2 - u^2 * (1 - (u / 0.75)^2),
                 cbind(loop, loop * cospi(s))),
    circles = case("Tangent circles", function(u, v) {
      (u^2 + v^2 - 0.75 * u) * (u^2 + v^2 + 0.75 * u)
    }, cbind(-cx, cy), cbind(cx, cy))
  )
}
