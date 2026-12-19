#ifndef ISOBANDF_SAMPLES_H
#define ISOBANDF_SAMPLES_H

#include <cpp11.hpp>
#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <unordered_map>
#include <vector>

namespace isobandf {

struct XY {
  double x, y;
  bool operator==(const XY& p) const { return x == p.x && y == p.y; }
};

struct XYHash {
  size_t operator()(const XY& p) const {
    size_t h = std::hash<double>()(p.x);
    return h ^ (std::hash<double>()(p.y) + 0x9e3779b9 + (h << 6) + (h >> 2));
  }
};

// Codes describe which side of *every* requested threshold a point is on.
// Missing samples use a separate code, so mask boundaries are followed too.
struct Sample {
  XY point;
  double value;
  int code;
};

class Samples {
  cpp11::function evaluate;
  std::vector<double> levels;
  std::unordered_map<XY, int, XYHash> index;
  std::vector<Sample> data;
  size_t done = 0;

 public:
  Samples(cpp11::function f, std::vector<double> breaks)
      : evaluate(f), levels(std::move(breaks)) {
    std::sort(levels.begin(), levels.end());
    levels.erase(std::unique(levels.begin(), levels.end()), levels.end());
  }

  const Sample& operator[](int id) const { return data[id]; }

  bool contains_level(double low, double high) const {
    auto next = std::lower_bound(levels.begin(), levels.end(), low);
    return next != levels.end() && *next <= high;
  }

  // Allocate IDs in request order. Two adjacent cells, or two bands that
  // share a boundary, always refer to the same sample.
  int request(XY p) {
    auto inserted = index.emplace(p, data.size());
    if (inserted.second) {
      if (data.size() >= std::numeric_limits<int>::max())
        cpp11::stop("Too many sample locations. Reduce the resolution.");
      data.push_back({p, NA_REAL, -1});
    }
    return inserted.first->second;
  }

  void flush(const char* stage, int depth) {
    cpp11::check_user_interrupt();
    if (done == data.size()) return;
    size_t n = data.size() - done;
    cpp11::writable::doubles x(n), y(n);
    for (size_t i = 0; i < n; ++i) {
      x[i] = data[done + i].point.x;
      y[i] = data[done + i].point.y;
    }
    cpp11::doubles values(evaluate(x, y, stage, depth));
    for (size_t i = 0; i < n; ++i) {
      Sample& s = data[done + i];
      s.value = values[i];
      if (std::isfinite(s.value)) {
        s.code = std::upper_bound(levels.begin(), levels.end(), s.value) -
          levels.begin();
      }
    }
    done = data.size();
  }
};

}  // namespace isobandf
#endif
