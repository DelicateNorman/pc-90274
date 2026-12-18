// First accepted site, with conditional probabilities rounded down.
// GCC C++17, 64-bit masks. Only the root's connected component matters.
#include <cstdint>
#include <iostream>
#include <map>
#include <unordered_map>
using namespace std;
using U = uint64_t;
constexpr U unit = U(1) << 56;
U closed[61], image[8][8][256];
unordered_map<U, U> saved;

U prob(U active) {
  U reached = 1, layer = 1;
  while (layer) {
    U u = 0;
    for (; layer; layer &= layer - 1)
      u |= closed[__builtin_ctzll(layer)];
    layer = u & active & ~reached;
    reached |= layer;
  }
  // Canonical representative under reflections and coordinate exchange.
  U s = reached;
  for (auto &table : image) {
    U a = 0;
    for (int k = 0; k < 8; ++k)
      a |= table[k][(reached >> (8 * k)) & 255];
    s = min(s, a);
  }
  auto it = saved.find(s);
  if (it != saved.end())
    return it->second;
  U sum = unit;
  for (U a = s & ~closed[0]; a; a &= a - 1)
    sum += prob(s & ~closed[__builtin_ctzll(a)]);
  return saved[s] = sum / __builtin_popcountll(s);
}

int main() {
  map<pair<int, int>, int> id;
  int n = 0;
  for (int d = 0; d <= 5; ++d)
    for (int x = -5; x <= 5; ++x)
      for (int y = -5; y <= 5; ++y)
        if (abs(x) + abs(y) == d)
          id[{x, y}] = n++;
  if (n != 61 || id.at({0, 0}) != 0)
    return 1;
  for (auto [p, i] : id) {
    auto [x, y] = p;
    for (auto [z, j] : id)
      if (abs(z.first - x) + abs(z.second - y) <= 1)
        closed[i] |= U(1) << j;
    int m = 0;
    for (int a : {x, -x})
      for (int c : {y, -y})
        for (auto v : {pair(a, c), pair(c, a)}) {
          U g = U(1) << id.at(v);
          for (int l = 0; l < 256; ++l)
            if ((l >> (i % 8)) & 1)
              image[m][i / 8][l] |= g;
          ++m;
        }
  }
  U z = prob((U(1) << n) - 1);
  cout << "root >= " << z << "/" << unit << "; states " << saved.size() << "\n";
  if (z != 26202887172999992ULL || saved.size() != 1640027 ||
      __uint128_t(z) * 10000 <= __uint128_t(unit) * 3636)
    return 1;
}
