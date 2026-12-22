#include "geometry.h"

// The ordinary grid path uses isoband. Check for cases that need our
// overflow-safe interpolation, exact saddle test or mask boundary walk.
[[cpp11::register]]
bool grid_needs_mesh_cpp(cpp11::doubles_matrix<> z,
                         cpp11::doubles low, cpp11::doubles high) {
  using Limits = std::numeric_limits<double>;
  std::vector<double> levels(low.begin(), low.end());
  levels.insert(levels.end(), high.begin(), high.end());
  std::sort(levels.begin(), levels.end());
  bool masked = false;
  for (int j = 1; j < z.ncol(); ++j) {
    for (int i = 1; i < z.nrow(); ++i) {
      double a = z(i-1, j-1), b = z(i, j-1), c = z(i, j), d = z(i-1, j);
      if (!(std::isfinite(a) && std::isfinite(b) &&
            std::isfinite(c) && std::isfinite(d))) {
        masked = true;
        continue;
      }
      double scale = std::max({std::abs(a), std::abs(b), std::abs(c), std::abs(d)});
      if (scale > Limits::max() / 4) return true;

      // Only levels strictly above the low diagonal and at or below
      // the high diagonal can give four crossings. The error bound covers
      // any summation order. It selects a solver, never decides a tie.
      double lower = std::min(std::max(a, c), std::max(b, d));
      double upper = std::max(std::min(a, c), std::min(b, d));
      if (lower >= upper) continue;
      double mean = (a + b + c + d) / 4;
      double error = 8 * Limits::epsilon() * scale + 4 * Limits::denorm_min();
      auto first = std::upper_bound(levels.begin(), levels.end(), lower);
      auto it = std::lower_bound(first, levels.end(), mean - error);
      if (it != levels.end() && *it <= upper && *it <= mean + error) return true;
    }
  }

  // Two diagonally opposite valid cells can meet at just one point.
  // Following their exposed edges as a single ring can pinch a hole
  // into its exterior, even though the signed area is still correct.
  if (!masked || !high.size()) return false;
  auto valid = [&](int i, int j) { return std::isfinite(z(i, j)); };
  for (int j = 1; j < z.ncol() - 1; ++j) {
    for (int i = 1; i < z.nrow() - 1; ++i) {
      if (!valid(i, j) || !valid(i-1, j) || !valid(i+1, j) ||
          !valid(i, j-1) || !valid(i, j+1)) continue;
      bool a = valid(i-1, j-1), b = valid(i+1, j-1);
      if (a != b && a == valid(i+1, j+1) && b == valid(i-1, j+1)) return true;
    }
  }
  return false;
}

[[cpp11::register]]
cpp11::writable::list contours_cpp(cpp11::function evaluate,
                                  cpp11::doubles x, cpp11::doubles y,
                                  cpp11::doubles low, cpp11::doubles high,
                                  std::string method, int min_depth,
                                  int max_depth, int refine, double lipschitz,
                                  int project_depth, bool asymptotic) {
  using namespace isobandf;
  bool bands = high.size() > 0;
  std::vector<double> breaks(low.begin(), low.end());
  breaks.insert(breaks.end(), high.begin(), high.end());
  Samples samples(evaluate, std::move(breaks));
  Mesh mesh(samples, x, y, bands);
  mesh.search(method, min_depth, max_depth, lipschitz);

  Vertices vertices(samples, method);
  Marcher marcher(samples, vertices, mesh, asymptotic);
  std::vector<Paths> paths(low.size());
  for (R_xlen_t i = 0; i < low.size(); ++i) {
    cpp11::check_user_interrupt();
    marcher.build(paths[i], low[i], bands ? high[i] : 0,
                  bands, method == "triangles");
  }
  vertices.refine(refine);
  vertices.reconstruct(x, y, project_depth);

  cpp11::writable::list out(low.size());
  for (R_xlen_t i = 0; i < low.size(); ++i)
    out[i] = paths[i].assemble(vertices, bands);
  return out;
}
