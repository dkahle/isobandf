#ifndef ISOBANDF_DUAL_H
#define ISOBANDF_DUAL_H

#include "samples.h"
#include <array>

namespace isobandf {

// Estimate normals at the actual edge intersections in a single batch.
// Clip differences to the search window so f need never be defined outside.
inline std::vector<XY> normals(Samples& samples, const std::vector<XY>& points,
                               cpp11::doubles x, cpp11::doubles y) {
  double dx = (x[1] - x[0]) * 1e-4;
  double dy = (y[1] - y[0]) * 1e-4;
  std::vector<std::array<int, 4>> stencils;
  for (XY p : points) {
    stencils.push_back({
      samples.request({std::max(x[0], p.x - dx), p.y}),
      samples.request({std::min(x[x.size() - 1], p.x + dx), p.y}),
      samples.request({p.x, std::max(y[0], p.y - dy)}),
      samples.request({p.x, std::min(y[y.size() - 1], p.y + dy)})
    });
  }
  samples.flush("normal", NA_INTEGER);

  std::vector<XY> out;
  for (const auto& s : stencils) {
    const Sample& l = samples[s[0]];
    const Sample& r = samples[s[1]];
    const Sample& b = samples[s[2]];
    const Sample& t = samples[s[3]];
    double u = (r.value - l.value) / (r.point.x - l.point.x);
    double v = (t.value - b.value) / (t.point.y - b.point.y);
    double len = std::hypot(u, v);
    if (std::isfinite(len) && len > 0) out.push_back({u / len, v / len});
    else out.push_back({0, 0});
  }
  return out;
}

// In 2D each branch supplies two tangent constraints. Their intersection
// minimizes the sum of squared normal distances. For unreliable fits use
// the surface-net point, which is always inside the cell.
inline XY dual_point(XY a, XY b, XY u, XY v, XY lo, XY hi) {
  double det = u.x * v.y - u.y * v.x;
  // Scale the cell to a square first so the axis units do not matter.
  double r = (hi.y - lo.y) / (hi.x - lo.x);
  double size = std::hypot(u.x, r * u.y) * std::hypot(v.x, r * v.y);
  if (r * std::abs(det) > 1e-5 * size) {
    double t = (v.x * (b.x - a.x) + v.y * (b.y - a.y)) / det;
    XY p = {a.x - t * u.y, a.y + t * u.x};
    if (p.x >= lo.x && p.x <= hi.x && p.y >= lo.y && p.y <= hi.y)
      return p;
  }
  return {a.x + (b.x - a.x) / 2, a.y + (b.y - a.y) / 2};
}

}  // namespace isobandf
#endif
