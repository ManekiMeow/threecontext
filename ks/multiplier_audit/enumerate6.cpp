// Enumerate exact support candidates in multiplier families of index 2 to 6.
// Build with g++ -O3 -std=c++17. Uses the GCC/Clang unsigned 128-bit type.
// With no arguments process all five indices. A single argument selects one.
// --templates drops both conditions that require the actual support to be
// invariant. Each output row is e, p, a primitive root, and masks in order 01
// 02 03 12 13 23. Bits 0 to e-1 denote nonzero classes. Bit e denotes the zero
// offset.

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <set>
#include <string>
#include <utility>
#include <vector>

using namespace std;
using Pattern = array<int, 6>;
using MaskSet = __uint128_t; // bit t means support mask t is available

namespace {
bool templates = false;
constexpr int P_LIMIT = 110000;
constexpr int MAX_CLASSES = 7; // including zero
constexpr int MAX_MASKS = 1 << MAX_CLASSES;
int e, p, h, g, nclasses, nmasks, zero_bit;
int cls[P_LIMIT], rep[MAX_CLASSES];
int rotate_mask[MAX_CLASSES][MAX_MASKS], neg[MAX_MASKS], weight[MAX_MASKS];
int forbidden[MAX_CLASSES][MAX_CLASSES][MAX_CLASSES][MAX_CLASSES][MAX_CLASSES];
MaskSet compatible[MAX_MASKS][MAX_MASKS], disjoint[MAX_MASKS];

bool is_prime(int n) {
  for (int j = 2; j * j <= n; ++j)
    if (n % j == 0)
      return false;
  return n >= 2;
}

int first(MaskSet s) {
  // Precondition s != 0.
  if (uint64_t(s))
    return __builtin_ctzll(uint64_t(s));
  return 64 + __builtin_ctzll(uint64_t(s >> 64));
}

void build_classes() {
  // Use the smallest primitive root. cls[0] is the separate zero class.
  for (g = 2;; ++g) {
    fill_n(cls, p, -1);
    cls[0] = e;
    rep[e] = 0;
    int x = 1, k = 0;
    while (cls[x] < 0) {
      cls[x] = k % e;
      if (k < e)
        rep[k] = x;
      x = int(1LL * x * g % p);
      ++k;
    }
    if (k == p - 1)
      return;
  }
}

bool all_nonzero_patterns_have_k4() {
  // Normalize the first two coordinates to 0 and 1. For each pair
  // cls(y), cls(y-1), count distinct triples cls(z), cls(z-1), cls(z-y).
  // If all triples occur, every set of six nonzero classes has a K4.
  memset(forbidden, 0, sizeof forbidden);
  int seen[MAX_CLASSES][MAX_CLASSES] = {};
  const int target = e * e * e;
  for (int y = 2; y < p; ++y) {
    int i = cls[y], j = cls[y - 1];
    int &count = seen[i][j];
    for (int z = 2; count < target && z < p; ++z) {
      if (z == y)
        continue;
      int &mask = forbidden[0][i][cls[z]][j][cls[z - 1]];
      int bit = 1 << cls[(z + p - y) % p];
      if (!(mask & bit)) {
        mask |= bit;
        ++count;
      }
    }
  }
  for (int i = 0; i < e; ++i)
    for (int j = 0; j < e; ++j)
      if (seen[i][j] < target)
        return false;
  return true;
}

void build_k4_table() {
  // For coordinates (0,x,y,z), store all possible 23 difference
  // classes for every choice of classes on the other five pairs.
  // Multiplication by the subgroup normalizes x to its representative.
  // Include all cases of repeated coordinate values.
  memset(forbidden, 0, sizeof forbidden);
  for (int i = 0; i < nclasses; ++i) {
    int x = rep[i];
    for (int y = 0; y < p; ++y) {
      int b = cls[y], c = cls[(y + p - x) % p];
      for (int z = 0; z < p; ++z) {
        forbidden[i][b][cls[z]][c][cls[(z + p - x) % p]] |=
            1 << cls[(z + p - y) % p];
      }
    }
  }
}

vector<int> build_triples() {
  for (int s = 0; s < nmasks; ++s) {
    for (int r = 0; r < e; ++r) {
      int rotated = s & zero_bit;
      for (int i = 0; i < e; ++i)
        if ((s >> i) & 1)
          rotated |= 1 << ((i + r) % e);
      rotate_mask[r][s] = rotated;
    }
    neg[s] = rotate_mask[((p - 1) / 2) % e][s];
    weight[s] =
        ((s & zero_bit) != 0) + __builtin_popcount(s & (zero_bit - 1)) * h;
  }
  // A two-step path 0 -> z -> rep[t] has difference classes i, j.
  int paths[MAX_CLASSES][MAX_CLASSES][MAX_CLASSES] = {};
  for (int t = 0; t < nclasses; ++t)
    for (int z = 0; z < p; ++z)
      ++paths[cls[z]][cls[(rep[t] + p - z) % p]][t];
  int none[MAX_MASKS][MAX_MASKS] = {}, one[MAX_MASKS][MAX_MASKS] = {};
  for (int a = 0; a < nmasks; ++a) {
    for (int b = 0; b < nmasks; ++b) {
      for (int t = 0; t < nclasses; ++t) {
        int count = 0;
        for (int i = 0; i < nclasses; ++i)
          if ((a >> i) & 1)
            for (int j = 0; j < nclasses; ++j)
              if ((b >> j) & 1)
                count += paths[i][j][t];
        if (count == 0)
          none[a][b] |= 1 << t;
        if (count == 1)
          one[a][b] |= 1 << t;
      }
    }
  }
  vector<int> masks;
  fill_n(disjoint, nmasks, 0);
  for (int a = 1; a < nmasks; ++a) {
    // Orthogonal rows have either no common position or at least two.
    if (weight[a] < 9 || (!templates && (one[a][neg[a]] & (zero_bit - 1))))
      continue;
    masks.push_back(a);
    for (int t = 0; t < nmasks; ++t)
      if (!(a & t))
        disjoint[t] |= MaskSet(1) << a;
  }
  // A missing two-step path forces a zero. A unique path forces a
  // nonzero. Apply to each of the three choices of intermediate part.
  auto fits = [&](int a, int b, int c) {
    return !(c & none[a][b]) && (templates || !(one[a][b] & ~c));
  };
  memset(compatible, 0, sizeof compatible);
  for (int a : masks)
    for (int b : masks)
      for (int c : masks) {
        if (fits(a, c, b) && fits(b, neg[c], a) && fits(neg[a], b, c))
          compatible[a][b] |= MaskSet(1) << c;
      }
  return masks;
}

bool canonical(Pattern initial) {
  // The caller already ensures the minimum possible first mask is a.
  // Consider every permutation and rotation attaining that first mask.
  auto [a, b, d, c, f, r] = initial;
  int m[4][4] = {{0, a, b, d},
                 {neg[a], 0, c, f},
                 {neg[b], neg[c], 0, r},
                 {neg[d], neg[f], neg[r], 0}};
  for (int i = 0; i < 4; ++i)
    for (int j = 0; j < 4; ++j)
      if (i != j) {
        for (int shift = 0; shift < e; ++shift) {
          const int *R = rotate_mask[shift];
          if (R[m[i][j]] != a)
            continue;
          for (int k = 0; k < 4; ++k)
            if (k != i && k != j) {
              int l = 6 - i - j - k;
              Pattern alt = {a,          R[m[i][k]], R[m[i][l]],
                             R[m[j][k]], R[m[j][l]], R[m[k][l]]};
              if (alt < initial)
                return false;
            }
        }
      }
  return true;
}

void enumerate() {
  build_k4_table();
  auto masks = build_triples();
  int minimum[MAX_MASKS];
  for (int s : masks) {
    minimum[s] = s;
    for (int i = 1; i < e; ++i)
      minimum[s] = min(minimum[s], rotate_mask[i][s]);
  }
  set<Pattern> answers;
  // Throughout use a,b,c for 01,02,12 and d,f,r for 03,13,23.
  // A lexicographic representative has a <= all rotations of every
  // mask, including their negatives. Also b <= d by swapping 2 and 3.
  for (int a : masks)
    if (a == minimum[a]) {
      MaskSet ok = 0;
      for (int s : masks)
        if (minimum[s] >= a)
          ok |= MaskSet(1) << s;
      for (int b : masks)
        if (minimum[b] >= a)
          for (int c : masks)
            if (minimum[c] >= a && ((compatible[a][b] >> c) & 1)) {
              // Union over the allowed classes of a,b,c. Index ban by
              // singleton choices for d,f. Its bits are forbidden for r.
              int ban[MAX_CLASSES][MAX_CLASSES] = {};
              for (int i = 0; i < nclasses; ++i)
                if ((a >> i) & 1)
                  for (int j = 0; j < nclasses; ++j)
                    if ((b >> j) & 1)
                      for (int k = 0; k < nclasses; ++k)
                        if ((c >> k) & 1)
                          for (int u = 0; u < nclasses; ++u)
                            for (int v = 0; v < nclasses; ++v)
                              ban[u][v] |= forbidden[i][j][u][k][v];

              // d,f,r must each include a nonzero class.
              bool possible = false;
              for (int u = 0; u < e; ++u)
                for (int v = 0; v < e; ++v)
                  if ((ban[u][v] & (zero_bit - 1)) != zero_bit - 1)
                    possible = true;
              if (!possible)
                continue;

              // Transpose the f and r positions to prefilter masks f.
              int transpose[MAX_CLASSES][MAX_CLASSES] = {};
              for (int u = 0; u < nclasses; ++u)
                for (int v = 0; v < nclasses; ++v)
                  for (int w = 0; w < e; ++w)
                    if ((ban[u][v] >> w) & 1)
                      transpose[u][w] |= 1 << v;

              for (int d : masks) {
                if (minimum[d] < a || d < b || !(ok & compatible[b][d]))
                  continue;
                if (weight[a] + weight[b] + weight[d] < 31)
                  continue;
                int banR[MAX_CLASSES] = {}, banF[MAX_CLASSES] = {};
                for (int u = 0; u < nclasses; ++u)
                  if ((d >> u) & 1) {
                    for (int v = 0; v < nclasses; ++v) {
                      banR[v] |= ban[u][v];
                      banF[v] |= transpose[u][v];
                    }
                  }
                // A possible f must leave at least one nonzero class
                // w available to r, so f must avoid all of banF[w].
                MaskSet choicesF = 0;
                for (int w = 0; w < e; ++w)
                  choicesF |= disjoint[banF[w]];
                choicesF &= ok & compatible[a][d];
                while (choicesF) {
                  int f = first(choicesF);
                  choicesF &= choicesF - 1;
                  if (weight[a] + weight[c] + weight[f] < 31)
                    continue;
                  int excluded = 0;
                  for (int v = 0; v < nclasses; ++v)
                    if ((f >> v) & 1)
                      excluded |= banR[v];
                  MaskSet choicesR = disjoint[excluded] & ok &
                                     compatible[b][d] & compatible[c][f];
                  while (choicesR) {
                    int r = first(choicesR);
                    choicesR &= choicesR - 1;
                    if (weight[b] + weight[c] + weight[r] < 31 ||
                        weight[d] + weight[f] + weight[r] < 31)
                      continue;
                    Pattern result = {a, b, d, c, f, r};
                    if (canonical(result))
                      answers.insert(result);
                  }
                }
              }
            }
    }
  for (const auto &row : answers) {
    cout << e << ' ' << p << ' ' << g;
    for (int mask : row)
      cout << ' ' << mask;
    cout << '\n';
  }
  cerr << e << ' ' << p << ' ' << answers.size() << '\n';
}
} // namespace

int main(int argc, char **argv) {
  int first_index = 2, last_index = 6;
  if (argc > 1 && string(argv[1]) == "--templates") {
    templates = true;
    ++argv;
    --argc;
  }
  if (argc == 2 && string(argv[1]).size() == 1 && '2' <= argv[1][0] &&
      argv[1][0] <= '6') {
    first_index = last_index = argv[1][0] - '0';
  } else if (argc != 1) {
    cerr << "Expected an optional single index 2 through 6.\n";
    return 1;
  }
  for (e = first_index; e <= last_index; ++e) {
    nclasses = e + 1;
    zero_bit = 1 << e;
    nmasks = 2 * zero_bit;
    const long long c = (e - 1) * (e - 1) * (2 * e + 1);
    for (h = 1;; ++h) {
      p = e * h + 1;
      long long x = p - 3 * e * e;
      if (x > 0 && x * x > c * c * p)
        break; // Proposition 5.16
      if (p >= P_LIMIT) {
        cerr << "Prime search exceeded array bounds.\n";
        return 1;
      }
      if (p < 20 || !is_prime(p))
        continue;
      build_classes();
      if (all_nonzero_patterns_have_k4())
        continue;
      if (p > 4000) {
        cerr << "Unexpected prime requiring full search: " << p << '\n';
        return 1;
      }
      enumerate();
    }
  }
}
