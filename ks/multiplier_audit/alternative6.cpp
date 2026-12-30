// Exhaustive multiplier support check for e = 6.
// Build with c++ -std=c++17 -O3 and run without arguments.
// Each output row is e, p, a primitive root and six masks in lexicographic
// part-pair order. Bits 0 through e-1 denote nonzero classes. Bit e is {0}.
// Compare the entire output with index6/census.txt.
//
// All array limits below are for e <= 6, p <= 105840.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <set>
#include <string>
#include <utility>
#include <vector>
using namespace std;
bool templates = false;
using P = array<int, 6>;
using U = __uint128_t;
const int pair_order[6][2] = {{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
int E, H, p, N, ALL, Z, rot[128][6], rev[128], cls[110000], rep[7];
int countbits(int n) { return __builtin_popcount(n); }
int lo(int t) { return __builtin_ctz(t); }
bool prime(int n) {
  for (int k = 2; k * k <= n; k++)
    if (n % k == 0)
      return false;
  return true;
}
int init() {
  H = (p - 1) / E;
  Z = 1 << E;
  N = 2 * Z;
  ALL = Z - 1;
  int g = 2;
  for (;; g++) {
    int a = g;
    int n = 1;
    while (a != 1) {
      n++;
      a = 1LL * a * g % p;
    }
    if (n == p - 1)
      break;
  }
  cls[0] = E;
  rep[E] = 0;
  for (int i = 0, a = 1; i < p - 1; i++, a = 1LL * a * g % p) {
    cls[a] = i % E;
    if (i < E)
      rep[i] = a;
  }
  for (int b = 0; b < N; b++) {
    for (int j = 0; j < E; j++)
      rot[b][j] = (b & Z) | (((b & ALL) << j) & ALL) | ((b & ALL) >> (E - j));
    rev[b] = rot[b][((p - 1) / 2) % E];
  }
  return g;
}
P canon(P a) {
  P best = a;
  int mat[4][4] = {};
  for (int i = 0; i < 6; i++) {
    int x = pair_order[i][0], y = pair_order[i][1];
    mat[x][y] = a[i];
    mat[y][x] = rev[a[i]];
  }
  int perm[4] = {0, 1, 2, 3};
  do {
    for (int t = 0; t < E; t++) {
      P b;
      for (int i = 0; i < 6; i++)
        b[i] = rot[mat[perm[pair_order[i][0]]][perm[pair_order[i][1]]]][t];
      best = min(best, b);
    }
  } while (next_permutation(perm, perm + 4));
  return best;
}
int sz[128], reach[128][128], single[128][128];
U match3[128][128];
bool isGood(int a, int b, int c) {
  // count common neighbours in the first part for vertices in the other two at
  // each offset in c
  return !(c & ~reach[a][b]) && (templates || !(single[a][b] & ~c));
}
void step() {
  int g = init();
  // generator-normalized K4 class relation (0,1,y,z)
  vector<int> buckets[7][7];
  for (int y = 0; y < p; y++)
    buckets[cls[y]][cls[(y + p - 1) % p]].push_back(y);
  int W[7][7][7][7] = {};
  bool some = false;
  for (int b = 0; b <= E; b++)
    for (int c = 0; c <= E; c++)
      for (int u = 0; u <= E; u++)
        for (int v = 0; v <= E; v++) {
          if (max(max(b, c), max(u, v)) == E && p > 4000)
            continue;
          int &s = W[b][c][u][v];
          for (int y : buckets[b][c]) {
            for (int z : buckets[u][v]) {
              s |= 1 << cls[(z - y + p) % p];
              if ((s & ALL) == ALL)
                break;
            }
            if ((s & ALL) == ALL)
              break;
          }
          if (max(max(b, c), max(u, v)) < E && (s & ALL) != ALL)
            some = true;
        }
  // Every support of size at least nine contains a nonzero class.
  // If every choice of six nonzero classes has a K4, no extension can pass.
  if (!some)
    return;
  if (p > 4000) {
    cerr << "Additional full check needed at p=" << p << endl;
    exit(1);
  }
  // finish collecting the zero-offset relation
  for (int y = 0; y < p; y++)
    W[cls[y]][cls[(y + p - 1) % p]][cls[y]][cls[(y + p - 1) % p]] |= Z;
  // A row and its distinct translate cannot meet in just one
  // position, since the inner product of the rows vanishes.
  vector<int> masks;
  for (int a = 1; a < N; a++) {
    sz[a] = H * countbits(a & ALL) + (a >= Z);
    if (sz[a] < 9)
      continue;
    bool bad = false;
    for (int t = 0; t <= E; t++) {
      int k = 0;
      for (int x = 0; x < p; x++)
        if ((a & (1 << cls[x])) && (a & (1 << cls[(x + rep[t]) % p])))
          k++;
      if (k == 1 && t < E)
        bad = true;
    }
    if (templates || !bad)
      masks.push_back(a);
  }
  // For two masks based at a common part, count middle vertices for
  // an endpoint separation in each class. Zero paths forbid the endpoint
  // edge and one path forces it. Test all three choices of middle part.
  for (int a = 0; a < N; a++)
    for (int b = 0; b < N; b++) {
      reach[a][b] = single[a][b] = 0;
      for (int t = 0; t <= E; t++) {
        int k = 0;
        for (int x = 0; x < p && k < 2; x++)
          if ((a & (1 << cls[x])) && (b & (1 << cls[(x + rep[t]) % p])))
            k++;
        if (k > 0)
          reach[a][b] |= 1 << t;
        if (k == 1)
          single[a][b] |= 1 << t;
      }
      match3[a][b] = 0;
    }
  for (int a : masks)
    for (int b : masks)
      for (int c : masks) {
        // positions 0,y,z; offset z-y of class in c
        if (isGood(a, b, c) && isGood(rev[a], c, b) &&
            isGood(rev[b], rev[c], a))
          match3[a][b] |= U(1) << c;
      }
  // For fixed nonzero classes i,j,k of the first triangle, store
  // all 216 possible all-nonzero extensions in a bitset. It is
  // necessary that *every* combination in a union be an extension.
  using TripleBits = bitset<216>;
  TripleBits ext[6][6][6];
  for (int i = 0; i < E; i++)
    for (int j = 0; j < E; j++)
      for (int k = 0; k < E; k++) {
        int r = (E - i) % E;
        for (int u = 0; u < E; u++)
          for (int v = 0; v < E; v++)
            for (int w = 0; w < E; w++) {
              int bad = W[(j + r) % E][(k + r) % E][(u + r) % E][(v + r) % E];
              if (!(bad & (1 << ((w + r) % E))))
                ext[i][j][k].set((u * E + v) * E + w);
            }
      }
  // Direct check for all offsets, including zero, when a nonzero
  // choice survived the check above. The extra masks are not rotated.
  auto f = [&](int b, int c, int u, int v) {
    int result = 0;
    for (int t = b; t; t &= t - 1)
      for (int h = c; h; h &= h - 1)
        for (int i = u; i; i &= i - 1)
          for (int j = v; j; j &= j - 1) {
            result |= W[lo(t)][lo(h)][lo(i)][lo(j)];
            if (result == ALL + Z)
              return result;
          }
    return result;
  };
  set<P> out;
  for (int a : masks) {
    // Use a smallest support as 01 and rotate a to its least mask.
    if (*min_element(rot[a], rot[a] + E) < a)
      continue;
    U allowed[128] = {};
    for (int w : masks)
      if (sz[w] >= sz[a])
        for (int j = 0; j < N; j++)
          if (!(w & j))
            allowed[j] |= U(1) << w;
    vector<pair<int, int>> tri;
    for (int b : masks)
      for (int c : masks)
        if (min(sz[b], sz[c]) >= sz[a] && ((match3[a][b] >> c) & 1))
          tri.emplace_back(b, c);
    for (auto [b, c] : tri) {
      TripleBits keep;
      keep.set();
      for (int i = a & ALL; i; i &= i - 1)
        for (int j = b & ALL; j; j &= j - 1)
          for (int k = c & ALL; k; k &= k - 1)
            keep &= ext[lo(i)][lo(j)][lo(k)];
      if (keep.none())
        continue;
      // Witness (u,v,w) must exist at every pair of nonzero choices
      // from u and v. Filter by just the least such choice.
      int kept[6][6] = {};
      int allowedV[128] = {};
      for (int i = 0; i < E; i++)
        for (int j = 0; j < E; j++)
          for (int k = 0; k < E; k++)
            if (keep.test((i * E + j) * E + k))
              kept[i][j] |= 1 << k;
      for (int u : masks) {
        int allow = Z;
        for (int j = 0; j < E; ++j) {
          bool every = true;
          for (int i = u & ALL; i; i &= i - 1)
            if (!kept[lo(i)][j])
              every = false;
          if (every)
            allow |= 1 << j;
        }
        allowedV[u] = allow;
      }

      for (auto [u, v] : tri) {
        if (v & ~allowedV[u])
          continue;
        int leftover = ALL;
        for (int i = u & ALL; i && leftover; i &= i - 1)
          for (int j = v & ALL; j; j &= j - 1)
            leftover &= kept[lo(i)][lo(j)];
        if (!leftover)
          continue;
        if (sz[b] + sz[u] + sz[a] < 31 || sz[c] + sz[v] + sz[a] < 31)
          continue;
        U possible = match3[b][u] & match3[c][v];
        if (!possible)
          continue;
        // With equal 0,1 coordinates, intersect the masks seen from each.
        // For nonzero separation of class j normalize it to 1, and rotate
        // the forbidden output mask back by j.
        int bad = (a & Z) ? reach[b & c][u & v] : 0;
        for (int j = 0; j < E; j++)
          if (a >> j & 1) {
            int k = (E - j) % E;
            bad |= rot[f(rot[b][k], rot[c][k], rot[u][k], rot[v][k])][j];
          }
        possible &= allowed[bad];
        while (possible) {
          int w = uint64_t(possible)
                      ? __builtin_ctzll(uint64_t(possible))
                      : 64 + __builtin_ctzll(uint64_t(possible >> 64));
          possible &= possible - 1;
          if (sz[w] + sz[b] + sz[c] < 31 || sz[w] + sz[u] + sz[v] < 31)
            continue;
          out.insert(canon({a, b, u, c, v, w}));
        }
      }
    }
  }
  cerr << E << " " << p << " " << out.size() << endl;
  for (auto a : out) {
    cout << E << " " << p << " " << g;
    for (int u : a)
      cout << " " << u;
    cout << "\n";
  }
  cout.flush();
}
int main(int argc, char **argv) {
  if (argc == 2 && string(argv[1]) == "--templates")
    templates = true;
  else if (argc != 1)
    return 1;
  // Proposition 5.16. Derive the last p to test using integer arithmetic.
  for (E = 6; E <= 6; E++) {
    int c = (E - 1) * (E - 1) * (2 * E + 1);
    for (p = 23;; p++) {
      long long a = p - 3 * E * E;
      if (a > 0 && a * a > 1LL * c * c * p)
        break;
      if (p > 105840) {
        cerr << "Range exceeded" << endl;
        return 1;
      }
      if ((p - 1) % E == 0 && prime(p))
        step();
    }
  }
}
