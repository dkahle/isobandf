contour_methods <- c("grid", "triangles", "quadtree", "trace",
                     "surface_nets", "dual", "project")

signed_ring_areas <- function(level) {
  indices <- split(seq_along(level$id), level$id)
  vapply(indices, function(i) {
    j <- c(i[-1], i[1])
    sum(level$x[i] * level$y[j] - level$x[j] * level$y[i]) / 2
  }, numeric(1))
}
