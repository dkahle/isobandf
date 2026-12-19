#ifndef ISOBANDF_MESH_H
#define ISOBANDF_MESH_H

#include "samples.h"
#include <array>
#include <unordered_set>

namespace isobandf {

struct Cell {
  int i, j;
  bool operator==(const Cell& c) const { return i == c.i && j == c.j; }
};

struct CellHash {
  size_t operator()(Cell c) const { return size_t(c.i) * 2654435761u + c.j; }
};

using CellSet = std::unordered_set<Cell, CellHash>;
using Corners = std::array<int, 4>;

struct Edge {
  int a, b;
};

struct Quad {
  Corners v;
  bool flip;
};

// Use indices on the finest lattice even at coarse scales. Only the axes
// and visited points are stored, never a dense adaptive elevation matrix.
class Mesh {
  Samples& samples;
  cpp11::doubles xs, ys;
  const int nx, ny;
  const bool bands;
  CellSet visited, masked;
  std::vector<Cell> frontier;
  std::vector<Cell> missing;

  int point(int i, int j) { return samples.request({xs[i], ys[j]}); }

  Corners corners(Cell c, int h = 1) {
    return {point(c.i, c.j), point(c.i + h, c.j),
            point(c.i + h, c.j + h), point(c.i, c.j + h)};
  }

  bool crosses(int a, int b) const {
    return samples[a].code != samples[b].code;
  }

  bool mixed(const Corners& v) const {
    return crosses(v[0], v[1]) || crosses(v[0], v[2]) || crosses(v[0], v[3]);
  }

  bool inside(Cell c) const {
    return c.i >= 0 && c.j >= 0 && c.i < nx && c.j < ny;
  }

  Cell adjacent(Cell c, int side) const {
    static const int di[] = {0, 1, 0, -1};
    static const int dj[] = {-1, 0, 1, 0};
    return {c.i + di[side], c.j + dj[side]};
  }

  void enqueue(Cell c) {
    if (inside(c) && visited.insert(c).second) frontier.push_back(c);
  }

  // With a Euclidean Lipschitz bound L, the value at any point differs
  // from that at its nearest corner by at most L times half a diagonal.
  bool possible(const Corners& v, double lipschitz) const {
    if (mixed(v)) return true;
    if (lipschitz <= 0 || samples[v[0]].code < 0) return false;
    double low = samples[v[0]].value, high = low;
    for (int a : v) {
      low = std::min(low, samples[a].value);
      high = std::max(high, samples[a].value);
    }
    XY a = samples[v[0]].point, b = samples[v[2]].point;
    double delta = lipschitz * (std::hypot(b.x - a.x, b.y - a.y) / 2);
    return samples.contains_level(low - delta, high + delta);
  }

  void subdivide(int start, int end, double lipschitz) {
    std::vector<Cell> current;
    int h = 1 << (end - start);
    for (int j = 0; j < ny; j += h)
      for (int i = 0; i < nx; i += h)
        current.push_back({i, j});

    for (int d = start; d < end && !current.empty(); ++d, h /= 2) {
      std::vector<Cell> children;
      for (Cell c : current) {
        if (!possible(corners(c, h), lipschitz)) continue;
        int m = h / 2;
        point(c.i + m, c.j);
        point(c.i, c.j + m);
        point(c.i + m, c.j + m);
        point(c.i + h, c.j + m);
        point(c.i + m, c.j + h);
        children.push_back(c);
        children.push_back({c.i + m, c.j});
        children.push_back({c.i, c.j + m});
        children.push_back({c.i + m, c.j + m});
      }
      samples.flush("subdivide", d + 1);
      current.swap(children);
    }
    for (Cell c : current) enqueue(c);
  }

  // Trace starts from straddling edges of the discovery grid. Bisect in
  // batches, retaining both halves when they bracket different thresholds.
  void seed(int start, int end) {
    struct Span { int i, j, dx, dy; };
    std::vector<Span> spans;
    int h = 1 << (end - start);
    for (int j = 0; j <= ny; j += h) {
      for (int i = 0; i <= nx; i += h) {
        int a = point(i, j);
        if (i < nx && crosses(a, point(i + h, j))) spans.push_back({i, j, h, 0});
        if (j < ny && crosses(a, point(i, j + h))) spans.push_back({i, j, 0, h});
      }
    }

    for (int d = start; d < end && !spans.empty(); ++d) {
      for (Span s : spans) point(s.i + s.dx / 2, s.j + s.dy / 2);
      samples.flush("bisect", d + 1);
      std::vector<Span> halves;
      for (Span s : spans) {
        int dx = s.dx / 2, dy = s.dy / 2;
        int i = s.i + dx, j = s.j + dy;
        int m = point(i, j);
        if (crosses(point(s.i, s.j), m)) halves.push_back({s.i, s.j, dx, dy});
        if (crosses(m, point(i + dx, j + dy))) halves.push_back({i, j, dx, dy});
      }
      spans.swap(halves);
    }
    for (Span s : spans) {
      enqueue({s.i, s.j});
      enqueue({s.i - s.dy, s.j - s.dx});
    }
  }

  // Follow changes across cell edges, including any crossings the coarse
  // search missed on the far side of a subdivision boundary.
  void walk(int depth) {
    while (!frontier.empty()) {
      std::vector<Cell> batch;
      batch.swap(frontier);
      for (Cell c : batch) corners(c);
      samples.flush("trace", depth);
      for (Cell c : batch) {
        Corners v = corners(c);
        if (!mixed(v)) continue;
        bool mask = false;
        for (int a : v) mask |= samples[a].code < 0;
        if (!mask) {
          quads.push_back({v, (c.i + c.j) % 2 == 1});
        } else if (bands) {
          missing.push_back(c);
          masked.insert(c);
        }
        for (int k = 0; k < 4; ++k) {
          int a = v[k], b = v[(k + 1) % 4];
          // Check the other side of finite edges of masked cells. If
          // valid, that side is part of the boundary of the domain.
          if (crosses(a, b) || (bands && mask && samples[a].code >= 0))
            enqueue(adjacent(c, k));
        }
      }
    }
  }

  void border(int a, int b, Cell c) {
    if (samples[a].code >= 0 && samples[b].code >= 0 && !masked.count(c))
      boundary.push_back({a, b});
  }

  void close_window() {
    // Each edge is directed with the valid domain on its left.
    for (int i = 0; i < nx; ++i) {
      border(point(i, 0), point(i + 1, 0), {i, 0});
      border(point(i + 1, ny), point(i, ny), {i, ny - 1});
    }
    for (int j = 0; j < ny; ++j) {
      border(point(nx, j), point(nx, j + 1), {nx - 1, j});
      border(point(0, j + 1), point(0, j), {0, j});
    }
    for (Cell c : missing) {
      Corners v = corners(c);
      for (int k = 0; k < 4; ++k) {
        Cell other = adjacent(c, k);
        if (inside(other)) border(v[(k + 1) % 4], v[k], other);
      }
    }
  }

 public:
  std::vector<Quad> quads;
  std::vector<Edge> boundary;

  Mesh(Samples& s, cpp11::doubles x, cpp11::doubles y, bool band)
      : samples(s), xs(x), ys(y), nx(x.size() - 1), ny(y.size() - 1), bands(band) {}

  void search(const std::string& method, int start, int end, double lipschitz) {
    bool dense = method == "grid" || method == "triangles";
    int h = dense ? 1 : 1 << (end - start);
    for (int j = 0; j <= ny; j += h)
      for (int i = 0; i <= nx; i += h)
        point(i, j);
    samples.flush(dense ? "grid" : "discover", dense ? NA_INTEGER : start);

    if (dense) {
      // Every location is known. The edge search simply selects relevant
      // cells and skips storing constant interiors.
      seed(0, 0);
    } else if (method == "trace") {
      seed(start, end);
    } else {
      subdivide(start, end, lipschitz);
    }

    if (bands) {
      // An open contour can enter or leave through any window edge.
      for (int i = 0; i < nx; ++i) {
        enqueue({i, 0});
        enqueue({i, ny - 1});
      }
      for (int j = 0; j < ny; ++j) {
        enqueue({0, j});
        enqueue({nx - 1, j});
      }
    }
    walk(end);
    if (bands) close_window();
  }
};

}  // namespace isobandf
#endif
