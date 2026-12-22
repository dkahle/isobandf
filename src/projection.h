#ifndef ISOBANDF_PROJECTION_H
#define ISOBANDF_PROJECTION_H

#include "samples.h"

namespace isobandf {

struct ProjectSegment {
  XY a, b, lo, hi;
  double level;
};

// Intersect a chord normal with the cell, limiting the search to a quarter
// of the chord length on either side. Clip rounding at the box boundary.
inline XY normal_probe(XY m, XY n, const ProjectSegment& s) {
  double t = 0.25;
  if (n.x != 0) t = std::min(t, ((n.x > 0 ? s.hi.x : s.lo.x) - m.x) / n.x);
  if (n.y != 0) t = std::min(t, ((n.y > 0 ? s.hi.y : s.lo.y) - m.y) / n.y);
  return {std::max(s.lo.x, std::min(s.hi.x, m.x + t * n.x)),
          std::max(s.lo.y, std::min(s.hi.y, m.y + t * n.y))};
}

// Predict with the midpoint, then solve f = level along the normal by
// secants. Each round bisects only the chords with a reliable correction.
inline std::vector<std::vector<XY>> project(
    Samples& samples, const std::vector<ProjectSegment>& segments, int rounds) {
  struct Trial {
    size_t segment, slot;
    int mid, left, right;
    int current = -1, result = -1;
    XY direction;
    double tolerance, min_step, previous, residual, t = 0, old_t = 1;
  };

  const double eps = std::numeric_limits<double>::epsilon();
  std::vector<std::vector<XY>> out(segments.size());
  for (int round = 0; round < rounds; ++round) {
    std::vector<Trial> trials;
    for (size_t i = 0; i < segments.size(); ++i) {
      const auto& s = segments[i];
      XY a = s.a;
      for (size_t j = 0; j <= out[i].size(); ++j) {
        XY b = j < out[i].size() ? out[i][j] : s.b;
        XY n = {a.y - b.y, b.x - a.x};
        XY m = {a.x + n.y / 2, a.y - n.x / 2};
        a = b;
        if (!(m.x > s.lo.x && m.x < s.hi.x && m.y > s.lo.y && m.y < s.hi.y))
          continue;
        Trial p{};
        p.segment = i;
        p.slot = j;
        p.mid = samples.request(m);
        p.left = samples.request(normal_probe(m, n, s));
        p.right = samples.request(normal_probe(m, {-n.x, -n.y}, s));
        trials.push_back(p);
      }
    }
    samples.flush("project", NA_INTEGER);

    for (auto& p : trials) {
      double a = samples[p.left].value, b = samples[p.right].value;
      double z = samples[p.mid].value, level = segments[p.segment].level;
      // Require a monotone bracket to avoid jumping between nearby branches.
      if (!((a < z && z < b) || (b < z && z < a))) continue;
      if (!(std::min(a, b) < level && level < std::max(a, b))) continue;
      const Sample& end = samples[(z < level) == (a > z) ? p.left : p.right];
      XY m = samples[p.mid].point;
      p.direction = {end.point.x - m.x, end.point.y - m.y};
      // A very short chord near a cell corner can amplify coordinate
      // roundoff even on a plane. Ignore motion below that scale.
      double dx = std::abs(p.direction.x), dy = std::abs(p.direction.y);
      double size = std::max(dx, dy);
      double scale = std::max(std::abs(m.x) * (dx / size), std::abs(m.y) * (dy / size));
      p.min_step = 8 * eps * scale / size;
      p.tolerance = std::max(std::abs(b * 1e-12 - a * 1e-12),
                             32 * eps * std::abs(level));
      p.residual = z - level;
      if (std::abs(p.residual) <= p.tolerance) continue;
      p.previous = end.value - level;
      p.current = p.mid;
    }

    // The normal coordinate runs from 0 (midpoint) to 1 (bracketing probe).
    // Reject extrapolation, stagnation and non-finite function values.
    for (int step = 0; step < 6; ++step) {
      bool pending = false;
      for (auto& p : trials) {
        if (p.current < 0) continue;
        double t = p.t - p.residual / (p.residual - p.previous) * (p.t - p.old_t);
        p.current = -1;
        if (!(t > p.min_step && t < 1)) continue;
        XY m = samples[p.mid].point;
        XY q = {m.x + t * p.direction.x, m.y + t * p.direction.y};
        const auto& s = segments[p.segment];
        if (!(q.x > s.lo.x && q.x < s.hi.x && q.y > s.lo.y && q.y < s.hi.y))
          continue;
        p.old_t = p.t;
        p.t = t;
        p.current = samples.request(q);
        pending = true;
      }
      if (!pending) break;
      samples.flush("project", NA_INTEGER);
      for (auto& p : trials) {
        if (p.current < 0) continue;
        double f = samples[p.current].value - segments[p.segment].level;
        if (!std::isfinite(f)) {
          p.current = p.result = -1;
          continue;
        }
        if (std::abs(f) <= p.tolerance) {
          p.result = p.current;
          p.current = -1;
          continue;
        }
        if (!(std::abs(f) < std::abs(p.residual))) {
          p.current = -1;
          continue;
        }
        // Estimate the remaining step from the two latest residuals. A steep
        // far probe can exaggerate the local slope. Keep an improved point
        // at the rounding limit while still trying to reach an exact root.
        double change = f - p.residual;
        if (std::isfinite(change) &&
            std::abs(f / change * (p.t - p.old_t)) <= p.min_step)
          p.result = p.current;
        p.previous = p.residual;
        p.residual = f;
      }
    }

    // Reverse insertion keeps all original slot indices valid.
    bool changed = false;
    for (auto p = trials.rbegin(); p != trials.rend(); ++p) {
      if (p->result < 0) continue;
      auto& path = out[p->segment];
      path.insert(path.begin() + p->slot, samples[p->result].point);
      changed = true;
    }
    if (!changed) break;
  }
  return out;
}

}  // namespace isobandf
#endif
