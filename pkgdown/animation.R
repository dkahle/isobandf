# Render README.Rmd to regenerate the replays and their benchmark together,
# then run pkgdown::build_site(). Site builds reuse the recorded timings.
# All coordinates use the unit square, including off-grid evaluations.
# The classic script and field image also work when viewed over file://.
write_animation <- function(f, curves) {
  dest <- "pkgdown/assets/quadtree"
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  depth <- isobandf::evaluations(curves)$depth
  levels <- as.numeric(names(curves))
  min_depth <- min(depth)
  max_depth <- max(depth)
  n <- 2^max_depth
  run <- function(method, ..., track = TRUE) {
    isobandf::isolines_f(f, 0:1, 0:1, levels, method = method, n = n + 1,
                         min_depth = min_depth, max_depth = max_depth,
                         track = track, ...)
  }

  # Preserve breaks between components, even when two loops have the same level.
  paths <- function(lines) {
    unname(do.call(c, lapply(lines, function(p) {
      lapply(split(seq_along(p$id), p$id), function(i) cbind(p$x[i], p$y[i]))
    })))
  }

  # Check that each illustration based on a shorter run uses exactly the
  # locations and values already available at this point in the longer run.
  prefix <- function(short, long) {
    a <- isobandf::evaluations(short)
    b <- isobandf::evaluations(long)
    stopifnot(identical(a, head(b, nrow(a))))
    max(a$batch)
  }

  record <- function(lines, after = 0L) {
    log <- isobandf::evaluations(lines)
    stopifnot(identical(log$order, seq_len(nrow(log))), !is.unsorted(log$batch),
              all(log$x >= 0 & log$x <= 1 & log$y >= 0 & log$y <= 1))
    rows <- which(log$batch > after)
    batches <- lapply(split(rows, log$batch[rows]), function(i) {
      stage <- log$stage[i[1]]
      depth <- log$depth[i[1]]
      batch <- list(stage = stage, depth = depth, xy = cbind(log$x[i], log$y[i]))
      # Show only known cells. During edge bisection the trace has seeds
      # but no complete fine cells yet, so keep the coarse preview.
      if (stage %in% c("discover", "subdivide", "trace") && max(i) < nrow(log)) {
        seen <- log[seq_len(max(i)), ]
        m <- 2^depth
        axis <- (0:m) / m
        z <- matrix(NA_real_, m + 1, m + 1)
        at <- m * cbind(seen$y, seen$x)
        stopifnot(all(at == round(at)))
        z[1 + at] <- seen$value
        batch$preview <- paths(isoband::isolines(axis, axis, z, levels))
      }
      batch
    })
    list(batches = unname(batches), contours = paths(lines), steps = list())
  }

  # The two-peak example has one disjoint four-point stencil per crossing.
  # Follow src/dual.h to recover the unit normals from the logged values.
  normals <- function(lines, chords) {
    log <- isobandf::evaluations(lines)
    s <- log[log$stage == "normal", ]
    i <- seq(1, nrow(s), by = 4)
    x <- s$x[i + 2]
    y <- s$y[i]
    crossings <- unique(do.call(rbind, paths(chords)))
    ordered <- function(p) p[order(p[, 1], p[, 2]), , drop = FALSE]
    stopifnot(nrow(s) == 4 * nrow(crossings),
              all(x == s$x[i + 3] & y == s$y[i + 1]),
              all(ordered(cbind(x, y)) == ordered(crossings)))
    u <- (s$value[i + 1] - s$value[i]) / (s$x[i + 1] - s$x[i])
    v <- (s$value[i + 3] - s$value[i + 2]) / (s$y[i + 3] - s$y[i + 2])
    len <- sqrt(u^2 + v^2)
    cbind(x, y, u / len, v / len)[is.finite(len) & len > 0, , drop = FALSE]
  }

  nets <- run("surface_nets")
  dual <- run("dual")
  project <- run("project")
  refined <- run("quadtree", refine = 8)
  first <- run("project", project_depth = 1)
  stopifnot(identical(isobandf::evaluations(curves), isobandf::evaluations(nets)))

  # In this example every chord accepts a correction in both rounds.
  # The replay draws each correction from its old chord midpoint, so
  # check that the new points really do alternate with the old vertices.
  check_projection <- function(before, after) {
    a <- paths(before)
    b <- paths(after)
    stopifnot(length(a) == length(b))
    for (i in seq_along(a)) {
      stopifnot(nrow(b[[i]]) == 2 * nrow(a[[i]]) - 1,
                all(a[[i]] == b[[i]][seq(1, nrow(b[[i]]), 2), ]))
    }
  }
  check_projection(refined, first)
  check_projection(first, project)

  # Store each shared prefix only once. The two regular methods visit the
  # same lattice in different orders, so each keeps its own log.
  methods <- list(
    quadtree = record(curves),
    trace = record(run("trace")),
    grid = record(run("grid")),
    triangles = record(run("triangles")),
    surface_nets = record(nets, prefix(curves, nets)),
    dual = record(dual, prefix(refined, dual)),
    project = record(project, prefix(refined, project))
  )
  refinement <- record(refined, prefix(curves, refined))$batches
  methods$dual$normals <- normals(dual, refined)
  methods$dual$steps <- list(list(label = "Refined chords", paths = paths(refined)))
  methods$project$steps <- list(list(label = "First projection", paths = paths(first)))
  first_call <- prefix(first, project)

  # Time complete isolines_f() calls, excluding logging, plotting and export.
  # Warm up each method and check that disabling tracking preserves its paths.
  iterations <- 101L
  ms <- vapply(names(methods), function(key) {
    stopifnot(identical(paths(run(key, track = FALSE)), methods[[key]]$contours))
    result <- bench::mark(run(key, track = FALSE), iterations = iterations,
                          check = FALSE, memory = FALSE, filter_gc = FALSE)
    stopifnot(result$n_itr == iterations)
    1000 * as.numeric(result$median)
  }, numeric(1))
  stopifnot(all(is.finite(ms) & ms > 0))
  # The static comparison table and the player use the very same medians.
  timing <- data.frame(method = names(ms), median_ms = ms, iterations = iterations,
                       r = as.character(getRversion()), platform = R.version$platform)
  write.csv(timing, "pkgdown/animation-times.csv", row.names = FALSE)

  # Retain enough significant digits to distinguish nearby secant probes.
  json <- function(x) jsonlite::toJSON(x, auto_unbox = TRUE, digits = 17, na = "null")
  writeLines(c(
    "// Generated by pkgdown/animation.R from the tracked searches in README.Rmd.",
    paste0("const contourData = ", json(list(n = n, levels = levels, methods = methods)), ";"),
    paste0("contourData.timing = ", json(list(ms = as.list(ms), iterations = iterations)), ";"),
    "{",
    "  const {quadtree, surface_nets, dual, project} = contourData.methods;",
    "  const mesh = quadtree.batches;",
    paste0("  const refinement = ", json(refinement), ";"),
    "  mesh[mesh.length - 1].preview = quadtree.contours;",
    "  surface_nets.steps.push({label: 'Square chords', paths: quadtree.contours});",
    "  surface_nets.batches = mesh;",
    "  refinement[refinement.length - 1].preview = dual.steps[0].paths;",
    "  dual.batches = mesh.concat(refinement, dual.batches);",
    "  project.batches = mesh.concat(refinement, project.batches);",
    "  project.steps.unshift(dual.steps[0]);",
    sprintf("  project.batches[%d].preview = project.steps[1].paths;", first_call - 1),
    "}"
  ), file.path(dest, "search.js"))

  # A separate raster for the viewer. No values from it enter the search.
  axis <- seq(0, 1, length.out = 768)
  field <- outer(rev(axis), axis, function(y, x) f(x, y))
  palette <- grDevices::colorRamp(c("#102C4A", "#165776", "#128689",
                                    "#52B59C", "#C6DF8F", "#FFCF63"))
  rgb <- palette(pmin(as.vector(field), 1)) / 255
  png::writePNG(array(rgb, c(dim(field), 3)), file.path(dest, "field.png"))
}
