#include "geometry.h"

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
