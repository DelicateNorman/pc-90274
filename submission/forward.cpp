// Independent forward propagation, with the diamond rotated to a square.
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <unordered_map>
using namespace std;
using U = uint64_t;
constexpr U all = (U(1) << 61) - 1, root = U(1) << 30, unit = U(1) << 62;
U leftmost, rightmost;
U rev[8][256], swapxy[8][256];

template <typename Table> U perm(U q, const Table &t) {
  U ans = 0;
  for (int k = 0; k < 8; ++k)
    ans += t[k][(q >> (8 * k)) & 255];
  return ans;
}
U reduce(U q) {
  U best = all;
  for (int i = 0; i < 4; ++i) {
    U a = perm(q, rev);
    best = min({best, a, q});
    q = perm(a, swapxy);
  }
  return best;
}
U grow(U q) {
  U a = q & ~leftmost, b = q & ~rightmost;
  return q | (a >> 6) | (b >> 5) | (a << 5) | (b << 6);
}

int main() {
  // Index (11u+v)/2, equal parity u,v in [0,10].
  for (int j = 0; j < 61; ++j) {
    int u = 2 * j / 11, v = 2 * j % 11;
    if (!v)
      leftmost += U(1) << j;
    if (v == 10)
      rightmost += U(1) << j;
    for (int c = 0; c < 256; ++c)
      if (c >> (j % 8) & 1) {
        rev[j / 8][c] += U(1) << ((11 * u + 10 - v) / 2);
        swapxy[j / 8][c] += U(1) << ((11 * v + u) / 2);
      }
  }
  unordered_map<U, U> mass[62];
  mass[61][all] = unit;
  U yes = 0, no = 0, dust = 0, count = 0;
  for (int n = 61; n > 0; --n) {
    for (auto [s, m] : mass[n]) {
      ++count;
      U a = m / n;
      dust += m % n;
      if (!a)
        continue;
      yes += a;
      no += a * (__builtin_popcountll(s & grow(root)) - 1);
      for (U r = s & ~grow(root); r; r -= r & -r) {
        U avail = s & ~grow(r & -r);
        U q = root, p = 0;
        while (p != q) {
          p = q;
          q = grow(p) & avail;
        }
        mass[__builtin_popcountll(q)][reduce(q)] += a;
      }
    }
    mass[n].clear();
  }
  cout << "forward: success " << yes << ", fail " << no << ", discarded "
       << dust << " out of " << unit << "; states " << count << "\n";
  // Each downward rounding of the alternative backward calculation
  // costs at most one 2^-56 unit per iteration along a path.
  U lower = 26202887172999992ULL * 64;
  if (yes + no + dust != unit || yes > lower + 61 * 64 || yes + dust < lower ||
      __uint128_t(yes) * 10000 <= __uint128_t(unit) * 3636)
    return 1;
}
