#ifndef ISOBANDF_GEOMETRY_H
#define ISOBANDF_GEOMETRY_H

#include "mesh.h"
#include "dual.h"
#include "projection.h"
#include <map>
#include <tuple>

namespace isobandf {

// Keep topology separate from coordinates. In particular, two crossings
// at exactly the same corner need not belong to the same contour.
class Vertices {
  struct Crossing {
    int a, b;  // ordered by function value
    double level;
  };

  Samples& samples;
  std::map<std::tuple<int, int, double>, int> ids;
  std::vector<Crossing> crossings;

 public:
  Vertices(Samples& s, const std::string& method)
      : samples(s), dual(method == "dual" || method == "surface_nets"),
        use_normals(method == "dual"), projection(method == "project") {}

  static int corner(int a) { return -a - 1; }

  int cross(int a, int b, double level) {
    if (samples[a].value > samples[b].value) std::swap(a, b);
    auto key = std::make_tuple(a, b, level);
    auto entry = ids.emplace(key, crossings.size());
    if (entry.second) crossings.push_back({a, b, level});
    return entry.first->second;
  }

  void refine(int rounds) {
    if (rounds == 0) return;
    std::vector<int> mid(crossings.size(), -1);
    for (int r = 0; r < rounds; ++r) {
      bool pending = false;
      for (size_t i = 0; i < crossings.size(); ++i) {
        // Even if b lies on the level, f may be flat there and the boundary
        // of the high region closer to a.
        const Crossing& c = crossings[i];
        XY a = samples[c.a].point, b = samples[c.b].point;
        XY m = {a.x + (b.x - a.x) / 2, a.y + (b.y - a.y) / 2};
        if (m == a || m == b) {
          mid[i] = -1;
          continue;
        }
        mid[i] = samples.request(m);
        pending = true;
      }
      if (!pending) break;
      samples.flush("refine", NA_INTEGER);
      for (size_t i = 0; i < crossings.size(); ++i) {
        if (mid[i] < 0) continue;
        Crossing& c = crossings[i];
        double z = samples[mid[i]].value;
        if (!std::isfinite(z))
          cpp11::stop("Non-finite value inside a crossing. Use refine = 0 or a finer mesh.");
        if (z < c.level) c.a = mid[i];
        else c.b = mid[i];
      }
    }
  }

  XY locate(int id) const {
    if (id < 0) return samples[-id - 1].point;
    const Crossing& c = crossings[id];
    const Sample& a = samples[c.a];
    const Sample& b = samples[c.b];
    if (c.level == b.value) return b.point;
    double dz = b.value - a.value;
    double t = std::isfinite(dz) ? (c.level - a.value) / dz :
      (c.level / 2 - a.value / 2) / (b.value / 2 - a.value / 2);
    return {a.point.x + t * (b.point.x - a.point.x),
            a.point.y + t * (b.point.y - a.point.y)};
  }

 private:
  struct Piece {
    int a, b, lo, hi;
    bool saddle;
  };

  bool dual, use_normals, projection;
  std::map<std::pair<int, int>, int> indices;
  std::vector<Piece> pieces;
  std::vector<std::vector<XY>> interior;

 public:
  // Canonicalize each contour segment so adjacent bands use precisely the
  // same geometry, even when the segment is traversed in reverse.
  int piece(int a, int b, int lo, int hi, bool saddle) {
    if (!dual && (!projection || saddle)) return -1;
    if (a > b) std::swap(a, b);
    auto entry = indices.emplace(std::make_pair(a, b), pieces.size());
    if (entry.second) pieces.push_back({a, b, lo, hi, saddle});
    return entry.first->second;
  }

  void reconstruct(cpp11::doubles x, cpp11::doubles y, int depth) {
    if (pieces.empty()) return;
    std::vector<XY> points;
    for (size_t i = 0; i < crossings.size(); ++i) points.push_back(locate(i));
    if (projection) {
      std::vector<ProjectSegment> segments;
      for (const Piece& p : pieces) {
        segments.push_back({points[p.a], points[p.b], samples[p.lo].point,
                            samples[p.hi].point, crossings[p.a].level});
      }
      interior = project(samples, segments, depth);
    } else {
      std::vector<XY> n;
      if (use_normals) n = normals(samples, points, x, y);
      for (const Piece& p : pieces) {
        // Keep the two branches of a saddle separate.
        bool fit = use_normals && !p.saddle;
        interior.push_back({dual_point(points[p.a], points[p.b],
                            fit ? n[p.a] : XY{0, 0}, fit ? n[p.b] : XY{0, 0},
                            samples[p.lo].point, samples[p.hi].point)});
      }
    }
  }

  bool is_dual(int piece) const { return dual && piece >= 0; }

  void append(std::vector<XY>& path, int piece, int start) const {
    if (piece < 0) return;
    const auto& points = interior[piece];
    if (start == pieces[piece].a)
      path.insert(path.end(), points.begin(), points.end());
    else
      path.insert(path.end(), points.rbegin(), points.rend());
  }
};

// Each directed arc has the selected region on the left. Crossing IDs
// match across cells without rounding, sorting by angle, or a tolerance.
class Paths {
  struct Arc { int a, b, piece; };
  std::vector<Arc> arcs;

 public:
  void add(int a, int b, int piece = -1) { arcs.push_back({a, b, piece}); }

  cpp11::writable::list assemble(const Vertices& vertices, bool bands) const {
    std::unordered_map<int, std::vector<int>> outgoing;
    std::unordered_set<int> incoming;
    for (size_t i = 0; i < arcs.size(); ++i) {
      outgoing[arcs[i].a].push_back(i);
      incoming.insert(arcs[i].b);
    }
    std::vector<bool> used(arcs.size());
    std::vector<double> x, y;
    std::vector<int> id;
    int group = 0;
    auto emit = [&](const std::vector<XY>& points, size_t first) {
      if (points.size() - first < (bands ? 3u : 2u)) return;
      ++group;
      for (size_t j = first; j < points.size(); ++j) {
        x.push_back(points[j].x);
        y.push_back(points[j].y);
        id.push_back(group);
      }
    };

    // Start open paths at their unique source, then take remaining cycles.
    for (int pass = 0; pass < 2; ++pass) {
      for (size_t i = 0; i < arcs.size(); ++i) {
        int start = arcs[i].a;
        if (used[i] || (!pass && incoming.count(start))) continue;
        std::vector<int> sequence;
        int edge = i;
        while (edge >= 0) {
          sequence.push_back(edge);
          used[edge] = true;
          const Arc& arc = arcs[edge];
          if (arc.b == start) break;
          edge = -1;
          auto next = outgoing.find(arc.b);
          if (next == outgoing.end()) break;
          for (int candidate : next->second) {
            if (used[candidate]) continue;
            if (edge < 0) edge = candidate;
            if (next->second.size() > 1) {
              // Turn left where masked cells meet diagonally.
              XY a = vertices.locate(arc.a), p = vertices.locate(arc.b);
              XY b = vertices.locate(arcs[candidate].b);
              if ((p.x - a.x) * (b.y - p.y) > (p.y - a.y) * (b.x - p.x)) {
                edge = candidate;
                break;
              }
            }
          }
        }
        const Arc& last = arcs[sequence.back()];
        bool closed = last.b == start;
        if (bands && !closed)
          cpp11::stop("Incomplete polygon boundary in contour mesh.");

        // In a dual mesh join cell representatives directly, preserving
        // exact end crossings at the domain boundary and mask.
        bool previous = closed && vertices.is_dual(last.piece);
        std::vector<XY> path;
        for (int index : sequence) {
          const Arc& arc = arcs[index];
          bool current = vertices.is_dual(arc.piece);
          if (!(previous && current)) path.push_back(vertices.locate(arc.a));
          vertices.append(path, arc.piece, arc.a);
          previous = current;
        }
        path.push_back(closed ? path.front() : vertices.locate(last.b));
        path.erase(std::unique(path.begin(), path.end()), path.end());
        if (!bands) {
          emit(path, 0);
          continue;
        }
        // An exact-level or mask pinch may visit one coordinate twice.
        // Peel off simple rings there and discard zero-width backtracks.
        std::unordered_map<XY, size_t, XYHash> seen;
        std::vector<XY> stack;
        for (XY p : path) {
          auto entry = seen.emplace(p, stack.size());
          if (entry.second) {
            stack.push_back(p);
          } else {
            size_t first = entry.first->second;
            emit(stack, first);
            while (stack.size() > first + 1) {
              seen.erase(stack.back());
              stack.pop_back();
            }
          }
        }
      }
    }
    using namespace cpp11::literals;
    return {"x"_nm = x, "y"_nm = y, "id"_nm = id};
  }
};

class Marcher {
  const Samples& samples;
  Vertices& vertices;
  const Mesh& mesh;
  bool asymptotic;

  // Compare the two diagonal products of a shifted bilinear interpolant.
  // Rescale before multiplying to avoid overflow on large finite inputs.
  bool connects_high(const int* v, double level) const {
    if (!asymptotic) {
      double center = 0;
      for (int k = 0; k < 4; ++k) center += samples[v[k]].value / 4;
      return center >= level;
    }
    double z[4], scale = std::abs(level);
    for (int k = 0; k < 4; ++k)
      scale = std::max(scale, std::abs(samples[v[k]].value));
    for (int k = 0; k < 4; ++k)
      z[k] = samples[v[k]].value / scale - level / scale;
    double det = z[0] * z[2] - z[1] * z[3];
    return samples[v[0]].value >= level ? det >= 0 : det <= 0;
  }

  // The edges of a cell are in counterclockwise order.
  void march(Paths& paths, const int* v, int n, double level, bool reverse) {
    int crossing[4], count = 0;
    bool high[4];
    for (int k = 0; k < n; ++k) high[k] = samples[v[k]].value >= level;
    for (int k = 0; k < n; ++k) {
      int j = (k + 1) % n;
      if (high[k] == high[j]) continue;
      crossing[k] = vertices.cross(v[k], v[j], level);
      ++count;
    }
    if (!count) return;
    int step = count == 4 && !connects_high(v, level) ? -1 : 1;
    for (int k = 0; k < n; ++k) {
      if (!high[k] || high[(k + 1) % n]) continue;
      int j = (k + step + n) % n;
      while (high[j] == high[(j + 1) % n]) j = (j + step + n) % n;
      int a = crossing[k], b = crossing[j];
      if (reverse) std::swap(a, b);
      paths.add(a, b, vertices.piece(a, b, v[0], v[2], count == 4));
    }
  }

  void contour(Paths& paths, double level, bool reverse, bool triangles) {
    if (!std::isfinite(level)) return;
    for (const Quad& q : mesh.quads) {
      if (triangles) {
        const Corners& v = q.v;
        int k = q.flip ? 1 : 0;
        int a[] = {v[k], v[k + 1], v[k + 2]};
        int b[] = {v[k + 2], v[(k + 3) % 4], v[k]};
        march(paths, a, 3, level, reverse);
        march(paths, b, 3, level, reverse);
      } else {
        march(paths, q.v.data(), 4, level, reverse);
      }
    }
  }

  void clip(Paths& paths, Edge e, double low, double high) {
    double a = samples[e.a].value, b = samples[e.b].value;
    if (std::max(a, b) < low || std::min(a, b) >= high) return;
    auto endpoint = [&](int id, double value) {
      if (value < low) return vertices.cross(e.a, e.b, low);
      if (value >= high) return vertices.cross(e.a, e.b, high);
      return Vertices::corner(id);
    };
    paths.add(endpoint(e.a, a), endpoint(e.b, b));
  }

 public:
  Marcher(const Samples& s, Vertices& v, const Mesh& m, bool decider)
      : samples(s), vertices(v), mesh(m), asymptotic(decider) {}

  void build(Paths& paths, double low, double high, bool bands, bool triangles) {
    if (bands && low == high) return;
    contour(paths, low, false, triangles);
    if (bands) {
      contour(paths, high, true, triangles);
      for (Edge e : mesh.boundary) clip(paths, e, low, high);
    }
  }
};

}  // namespace isobandf
#endif
