# Render README.Rmd to regenerate these assets, then run pkgdown::build_site().
# Both the data and the field image are local so the page works over file://.
write_animation <- function(f, curves) {
  dest <- "pkgdown/assets/quadtree"
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  log <- isobandf::evaluations(curves)
  levels <- as.numeric(names(curves))
  n <- 2^max(log$depth)
  stopifnot(identical(log$order, seq_len(nrow(log))),
            !is.unsorted(log$batch), all(log$x * n == round(log$x * n)),
            all(log$y * n == round(log$y * n)))

  # Preserve breaks between components, even when two loops have the same level.
  paths <- function(lines) {
    unname(lapply(lines, function(p) {
      unname(lapply(split(seq_along(p$id), p$id), function(i) {
        cbind(p$x[i], p$y[i])
      }))
    }))
  }

  # Preview the contours using only values known at the end of each depth.
  # Missing nodes stay masked. The last frame uses the actual isobandf result.
  batches <- lapply(split(seq_len(nrow(log)), log$batch), function(i) {
    depth <- log$depth[i[1]]
    batch <- list(stage = log$stage[i[1]], depth = depth,
                  xy = n * cbind(log$x[i], log$y[i]))
    if (depth < max(log$depth)) {
      seen <- log[seq_len(max(i)), ]
      m <- 2^depth
      axis <- (0:m) / m
      z <- matrix(NA_real_, m + 1, m + 1)
      z[1 + m * cbind(seen$y, seen$x)] <- seen$value
      batch$preview <- paths(isoband::isolines(axis, axis, z, levels))
    }
    batch
  })
  data <- list(n = n, levels = levels, batches = unname(batches),
               contours = paths(curves))
  json <- jsonlite::toJSON(data, auto_unbox = TRUE, digits = 6)
  writeLines(c("// Generated from the tracked search in README.Rmd.",
               paste0("const quadtreeData = ", json, ";")),
             file.path(dest, "search.js"))

  # A separate raster for the viewer. No values from it enter the search.
  axis <- seq(0, 1, length.out = 768)
  field <- outer(rev(axis), axis, function(y, x) f(x, y))
  palette <- grDevices::colorRamp(c("#102C4A", "#165776", "#128689",
                                    "#52B59C", "#C6DF8F", "#FFCF63"))
  rgb <- palette(pmin(as.vector(field), 1)) / 255
  png::writePNG(array(rgb, c(dim(field), 3)), file.path(dest, "field.png"))
}
