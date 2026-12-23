# Small examples for the method articles. In each pair the orange reference
# comes from an analytic curve and the navy path comes from isolines_f().
method_detail <- function(method) {
  navy <- "#193B5C"
  teal <- "#078071"
  orange <- "#C0531B"
  mesh <- "#B9CDCF"
  old <- par(mfrow = c(1, 2), mar = c(.1, .4, 1.8, .4),
             oma = c(1.8, 0, 0, 0), cex = 1, lend = "round")
  on.exit(par(old))

  panel <- function(label, cells = 1, lim = 0:1) {
    plot.new()
    bounds <- lim + c(-1, 1) * diff(lim) * if (method == "grid") .08 else .04
    plot.window(bounds, bounds, asp = 1, xaxs = "i", yaxs = "i")
    title(label, line = .25, col.main = navy, cex.main = 1.15)
    rect(lim[1], lim[1], lim[2], lim[2], col = "#F5F8F7", border = mesh)
    if (cells > 1) {
      at <- lim[1] + seq_len(cells - 1) * diff(lim) / cells
      segments(at, lim[1], at, lim[2], col = mesh)
      segments(lim[1], at, lim[2], at, col = mesh)
    }
  }
  contour <- function(f, level = 0, ...) {
    isobandf::isolines_f(f, 0:1, 0:1, level, method = method, track = TRUE, ...)
  }
  exact <- function(x, y) lines(x, y, lwd = 6, col = orange)
  circle <- function(a, b, r) {
    theta <- seq(0, 2 * pi, length.out = 401)
    exact(a + r * cos(theta), b + r * sin(theta))
  }
  path <- function(result, size = 1.1) {
    p <- result[[1]]
    for (i in split(seq_along(p$id), p$id)) {
      lines(p$x[i], p$y[i], col = navy, lwd = 2.5)
      points(p$x[i], p$y[i], pch = 21, bg = "white", col = navy,
             cex = size, lwd = 1.5)
    }
  }

  if (method == "grid") {
    # The diagonal products are 8 and 16, but the corner sum is positive.
    f <- function(x, y) 8 - 12 * (x + y) + 17 * x * y
    for (rule in c("mean", "asymptotic")) {
      panel(if (rule == "mean") "Mean" else "Asymptotic")
      result <- contour(f, n = 2, decider = rule)
      s <- isobandf::evaluations(result)
      symbols(s$x, s$y, circles = rep(.066, 4), inches = FALSE,
              bg = teal, fg = NA, add = TRUE)
      text(s$x, s$y, s$value, col = "white", font = 2, cex = .96)
      for (x in list(seq(0, 2/3, length.out = 201), seq(.8, 1, length.out = 201))) {
        exact(x, (8 - 12 * x) / (12 - 17 * x))
      }
      path(result)
    }
  } else if (method == "triangles") {
    for (reflected in c(FALSE, TRUE)) {
      panel(if (reflected) "Reflected crease" else "Aligned crease")
      flip <- function(x) if (reflected) 1 - x else x
      f <- function(x, y) flip(x) + y - 1 + abs(flip(x) - y) / 2
      segments(0, 0, 1, 1, col = teal, lty = 2, lwd = 2)
      exact(flip(c(0, .5, 2/3)), c(2/3, .5, 0))
      path(contour(f, n = 2))
    }
  } else if (method == "quadtree") {
    # Zoom in on the one initial cell that contains the entire loop.
    f <- function(x, y) sqrt((x - 3/8)^2 + (y - 3/8)^2)
    for (bound in list(NULL, 1)) {
      panel(if (is.null(bound)) "No bound" else "Lipschitz bound of 1",
            lim = c(.25, .5))
      result <- contour(f, .075, min_depth = 2, max_depth = 5, lipschitz = bound)
      s <- isobandf::evaluations(result)
      points(s$x, s$y, col = teal, pch = 16, cex = ifelse(s$depth == 2, 1.2, .68))
      circle(3/8, 3/8, .075)
      path(result, .68)
    }
  } else if (method == "trace") {
    f <- function(x, y) pmin((x - .25)^2 + (y - .25)^2,
                            (x - .625)^2 + (y - .625)^2)
    for (d in 2:3) {
      panel(if (d == 2) "One loop seeded" else "Both loops seeded", 2^d)
      result <- contour(f, .14^2, min_depth = d, max_depth = 4)
      s <- isobandf::evaluations(result)
      initial <- s$stage == "discover"
      points(s$x[initial], s$y[initial], col = teal, pch = 16, cex = .88)
      circle(.25, .25, .14)
      circle(.625, .625, .14)
      path(result, .5)
    }
  } else if (method == "surface_nets") {
    f <- function(x, y) abs(x - .5) + abs(y - .5)
    for (d in 1:2) {
      panel(if (d == 1) "Two cells per side" else "Four cells per side", 2^d)
      exact(c(.5, .9, .5, .1, .5), c(.1, .5, .9, .5, .1))
      # Quadtree returns the edge crossings shared by the two methods.
      edge <- isobandf::isolines_f(f, 0:1, 0:1, .4, max_depth = d)[[1]]
      path(contour(f, .4, max_depth = d), if (d == 1) 1.1 else .9)
      points(edge$x, edge$y, pch = 21, col = "white", bg = teal,
             cex = if (d == 1) 1.2 else 1)
    }
  } else if (method == "dual") {
    for (arc in c(FALSE, TRUE)) {
      panel(if (arc) "Circular arc" else "Square corner")
      if (arc) {
        f <- function(x, y) sqrt(x^2 + y^2)
        theta <- seq(0, pi / 2, length.out = 201)
        exact(.8 * cos(theta), .8 * sin(theta))
      } else {
        f <- function(x, y) pmax(x, y)
        exact(c(0, .8, .8), c(.8, .8, 0))
      }
      segments(.8, 0, 0, .8, col = teal, lty = 2, lwd = 2)
      path(contour(f, .8, max_depth = 0))
    }
  } else if (method == "project") {
    for (h in c(.16, .4)) {
      panel(if (h < .25) "Within reach" else "Beyond the probes")
      height <- function(x) .35 + 4 * h * x * (1 - x)
      f <- function(x, y) y - height(x)
      result <- contour(f, max_depth = 0, project_depth = 1)
      s <- isobandf::evaluations(result)
      s <- s[s$stage == "project", ]
      probes <- s[s$batch == min(s$batch), ]
      segments(.5, min(probes$y), .5, max(probes$y), col = teal, lty = 2, lwd = 2)
      x <- seq(0, 1, length.out = 201)
      exact(x, height(x))
      path(result)
      points(probes$x, probes$y, col = "white", bg = teal, pch = 21, cex = 1.1)
    }
  }

  # Use the outer margin so both panels share one key.
  key <- switch(method, grid = "Corner height", triangles = "Diagonal",
                quadtree = "Samples", trace = "Initial samples",
                surface_nets = "Edge crossings", dual = "Chord",
                project = "First probes")
  dashed <- method %in% c("triangles", "dual")
  labels <- c("Exact curve", "Returned path", key)
  legend(grconvertX(.5, "ndc"), grconvertY(.046, "ndc"), labels,
         col = c(orange, navy, teal), text.col = navy, pt.bg = "white",
         lty = c(1, 1, if (dashed) 2 else NA), lwd = c(6, 2.5, 2),
         pch = c(NA, 21, if (dashed) NA else 16), pt.lwd = 1.5,
         xjust = .5, yjust = .5, bty = "n", horiz = TRUE,
         xpd = NA, text.width = strwidth(labels) + strwidth("   ") * c(1, 1, 0),
         x.intersp = .6)
}

method_detail_text <- function(method) {
  switch(method,
    grid = paste(
      "Take the zero contour of $8-12(x+y)+17xy$ with `n = 2`.",
      "On the left the positive corner mean connects the two positive regions.",
      "On the right `decider = \"asymptotic\"` uses the saddle height $-8/17$.",
      "It keeps those regions separate, matching the way the exact branches",
      "meet the edges. Both rules still draw straight segments."
    ),
    triangles = paste(
      "The field $x+y-1+|x-y|/2$ is linear on each side of the diagonal.",
      "With `n = 2`, the left path follows the exact zero contour through",
      "its corner. On the right, replacing $x$ with $1-x$ reflects the",
      "crease while the mesh stays fixed. The path cuts across the bend."
    ),
    quadtree = paste(
      "Contour the distance to $(3/8, 3/8)$ at level $0.075$ with depths",
      "2 through 5. This close-up shows a single initial cell.",
      "On the left, all four corners lie outside the circle, so the search",
      "stops. On the right, `lipschitz = 1` allows for the drop in distance",
      "inside the cell. Subdivision reveals the loop."
    ),
    trace = paste(
      "Take the smaller of the squared distances to $(1/4, 1/4)$ and",
      "$(5/8, 5/8)$ at level $0.14^2$. On the left, `min_depth = 2`",
      "places a sample inside only the lower loop. On the right,",
      "`min_depth = 3` puts samples inside both. Both searches end at",
      "`max_depth = 4`."
    ),
    surface_nets = paste(
      "The level $0.4$ of $|x-0.5|+|y-0.5|$ is a diamond. At depth 1",
      "on the left, all four edge crossings are exact. Joining the midpoints",
      "produces a square with half the area of the diamond. At depth 2 on",
      "the right, the path clips the tips and encloses 93% of the exact area."
    ),
    dual = paste(
      "At level $0.8$, the fields $\\max(x,y)$ and $\\sqrt{x^2+y^2}$ cross",
      "the same two edges at the same points. With `max_depth = 0`, the",
      "tangent fit recovers the square corner on the left. The arc on the",
      "right has the same endpoint tangents, so the fit puts a corner",
      "outside the circle. Subdivide to give it more local information."
    ),
    project = paste(
      "Trace $y = 0.35 + 4hx(1-x)$ in one cell with `project_depth = 1`.",
      "The chord has length 1, so each probe can reach $0.25$ from its",
      "midpoint. On the left, $h = 0.16$ puts the peak within reach.",
      "On the right, $h = 0.4$ puts it above both probes and the solver",
      "keeps the chord. Increase `max_depth` to start from shorter chords."
    )
  )
}

method_detail_alt <- function(method) {
  switch(method,
    grid = "Four edge crossings. The mean pairs the wrong arms of the hyperbola. The asymptotic rule pairs them correctly.",
    triangles = "A diagonal follows the crease in the first panel and crosses it in the second, where the contour loses its corner.",
    quadtree = "All four corners miss a small circle. A distance bound triggers new samples that reveal it.",
    trace = "The coarse search finds one of two circles. A finer initial mesh starts a walk around each circle.",
    surface_nets = "The coarse path connects the midpoints of the four sides of a diamond. The finer path nearly reaches all four tips.",
    dual = "The tangent fit gives a square corner for both the true corner and the circular arc.",
    project = "A midpoint rises to the lower of two peaks. Under the taller peak the probes fall short and the straight chord stays in place."
  )
}
