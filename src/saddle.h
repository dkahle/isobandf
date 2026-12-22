#ifndef ISOBANDF_SADDLE_H
#define ISOBANDF_SADDLE_H

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>

namespace isobandf {

// Only a four-crossing cell needs this predicate. A one-bit error can
// reconnect entire paths, so decide the sign exactly for the supplied
// doubles, including subnormals. We need at most six signed products.
class SaddleSum {
  using Word = std::int64_t;
  using Limits = std::numeric_limits<double>;
  static constexpr int bits = 26;
  static constexpr Word base = Word{1} << bits;
  static constexpr int first = Limits::min_exponent - Limits::digits + 1;
  static constexpr int last = (Limits::max_exponent - first) / bits + 2;
  std::array<Word, 2 * last + 1> sum{};

  // Align each significand to a common base-2^26 grid. Even if only
  // one bit fits in the leading digit, two more hold the remaining 52.
  struct Factor {
    int offset;
    Word digit[3];
    explicit Factor(double x) {
      int e;
      double m = std::frexp(x, &e);
      e -= first;
      offset = e / bits;
      m = std::ldexp(m, e % bits + 1);
      for (int i = 2; i >= 0; --i) {
        digit[i] = static_cast<Word>(m);
        m = (m - digit[i]) * base;
      }
    }
  };

 public:
  void add(double x, double y) {
    if (x == 0 || y == 0) return;
    Factor a(x), b(y);
    // At most 18 contributions per slot, each smaller than 2^52.
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        sum[a.offset + b.offset + i + j] += a.digit[i] * b.digit[j];
  }

  bool nonnegative() const {
    // Round carries down, leaving nonnegative remainders in every slot.
    Word carry = 0;
    for (Word x : sum) {
      x += carry;
      carry = x / base - (x % base < 0);
    }
    return carry >= 0;
  }
};

// a,c are the high diagonal. Expand the determinant before subtracting
// the level so even a tiny shift of a symmetric saddle is retained.
inline bool saddle_high(double a, double b, double c, double d,
                        double level, bool asymptotic) {
  SaddleSum sum;
  if (asymptotic) {
    // (a - level)(c - level) - (b - level)(d - level)
    sum.add(a, c);
    sum.add(-b, d);
    sum.add(-level, a);
    sum.add(-level, c);
    sum.add(level, b);
    sum.add(level, d);
  } else {
    sum.add(a, 1);
    sum.add(b, 1);
    sum.add(c, 1);
    sum.add(d, 1);
    sum.add(level, -4);
  }
  return sum.nonnegative();
}

}  // namespace isobandf
#endif
