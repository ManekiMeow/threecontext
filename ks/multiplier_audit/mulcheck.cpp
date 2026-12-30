#include <bits/stdc++.h>
using namespace std;
using m64 = unsigned long long;
using T = array<int, 6>;
int single[6][6][6][6][6], permitted[64][64], C[40000], card[64], corr[6][6][6],
    part[6], scalar[6][64], neg[64];
m64 extendible[64][64], avoid[64];
bool prime(long long x) {
  for (long long j = 2; j * j <= x; ++j)
    if (x % j == 0)
      return false;
  return true;
}
int main() {
  int maxp = 40000;
  for (int e = 2; e <= 5; ++e)
    for (int h = 1; h * e + 1 <= maxp; ++h) {
      int p = e * h + 1;
      long long w = (e - 1) * (e - 1) * (2 * e + 1);
      if (p > 3 * e * e &&
          1LL * (p - 3 * e * e) * (p - 3 * e * e) > p * w * w) {
        cerr << "last test p<" << p << " e=" << e << "\n";
        break;
      }
      if (p < 20 || !prime(p))
        continue;
      int L = e + 1, Z = 1 << e, M = Z * 2;
      int g = 1;
      for (;;) {
        ++g;
        fill_n(C, p, -1);
        C[0] = e;
        part[e] = 0;
        int x = 1, k = 0;
        for (; k < p - 1 && C[x] < 0; ++k, x = x * g % p) {
          C[x] = k % e;
          if (k < e)
            part[k] = x;
        }
        if (k == p - 1)
          break;
      }
      // For large p, for each class pair (C[y],C[y-1]) find all triples
      // C[z],C[z-1],C[z-y].
      memset(single, 0, sizeof single);
      if (p > 1000) {
        int done[5][5] = {};
        for (int y = 2; y < p; y++) {
          int i = C[y], j = C[y - 1];
          int &t = done[i][j];
          if (t == e * e * e)
            continue;
          for (int z = 2; t < e * e * e && z < p; z++)
            if (z != y) {
              int &u = single[0][i][C[z]][j][C[z - 1]];
              int v = 1 << C[(z + p - y) % p];
              if ((u & v) == 0) {
                u += v;
                t++;
              }
            }
        }
        for (int i = 0; i < e; i++)
          for (int j = 0; j < e; j++)
            assert(done[i][j] == e * e * e);
        continue;
      }
      bool alltrue = true;
      for (int ai = 0; ai < L; ai++) {
        int x = part[ai];
        for (int y = 0; y < p; y++)
          for (int z = 0; z < p; z++) {
            single[ai][C[y]][C[z]][C[(y + p - x) % p]][C[(z + p - x) % p]] |=
                1 << C[(z + p - y) % p];
          }
        if (ai == 0)
          for (int b = 0; b < e; b++)
            for (int c = 0; c < e; c++)
              for (int d = 0; d < e; d++)
                for (int f = 0; f < e; f++)
                  if ((single[0][b][c][d][f] & (Z - 1)) != Z - 1)
                    alltrue = false;
        if (alltrue)
          break;
      }
      if (alltrue)
        continue;
      memset(corr, 0, sizeof corr);
      // x -> z -> y uses z in class i, y−z in class j.
      for (int t = 0; t < L; ++t)
        for (int z = 0; z < p; ++z)
          corr[C[z]][C[(part[t] + p - z) % p]][t]++;
      for (int s = 0; s < M; ++s) {
        for (int r = 0; r < e; ++r) {
          int o = s & Z;
          for (int i = 0; i < e; ++i)
            if (s >> i & 1)
              o += 1 << ((i + r) % e);
          scalar[r][s] = o;
        }
        neg[s] = scalar[(p - 1) / 2 % e][s];
      }
      auto go = [&](int a, int b, int c) {
        int v = permitted[a][b];
        return !(c & (v >> 8)) && (c | (v & 255)) == c;
      };
      for (int a = 0; a < M; ++a)
        for (int b = 0; b < M; ++b) {
          permitted[a][b] = 0;
          for (int k = 0; k < L; ++k) {
            int cnt = 0;
            for (int i = 0; i < L; ++i)
              if (a >> i & 1)
                for (int j = 0; j < L; ++j)
                  if (b >> j & 1)
                    cnt += corr[i][j][k];
            if (cnt <= 1)
              permitted[a][b] += 1 << (cnt == 1 ? k : 8 + k);
          }
        }
      vector<int> masks;
      fill_n(avoid, M, 0);
      for (int i = 0; i < M; i++) {
        card[i] = (!!(i & Z)) + __builtin_popcount(i & (Z - 1)) * h;
        if (card[i] >= 9 && (permitted[i][neg[i]] & (Z - 1)) == 0) {
          masks.push_back(i);
          for (int t = 0; t < M; ++t)
            if (!(i & t))
              avoid[t] |= 1ull << i;
        }
      }
      set<T> out;
      memset(extendible, 0, sizeof extendible);
      // a=01,b=02,c=12
      for (int a : masks)
        for (int b : masks)
          for (int c : masks) {
            if (go(a, c, b) && go(b, neg[c], a) && go(neg[a], b, c))
              extendible[a][b] |= 1ull << c;
          }
      // Normalize only 01 by minimum numeric mask (not by size). Each other
      // mask at least a under any scalar.
      int minimum[64];
      for (int a : masks) {
        minimum[a] = a;
        for (int i = 1; i < e; i++)
          minimum[a] = min(minimum[a], scalar[i][a]);
      }
      for (int a : masks)
        if (a == minimum[a]) {
          vector<pair<int, int>> pairs;
          m64 ok = 0;
          for (int b : masks)
            if (minimum[b] >= a) {
              ok |= 1ull << b;
              for (int c : masks)
                if (minimum[c] >= a && (extendible[a][b] >> c & 1))
                  pairs.push_back({b, c});
            }
          for (auto [b, c] : pairs) {
            int forbid[6][6] = {};
            for (int i = 0; i < L; ++i)
              if (a >> i & 1)
                for (int j = 0; j < L; ++j)
                  if (b >> j & 1)
                    for (int k = 0; k < L; ++k)
                      if (c >> k & 1)
                        for (int r = 0; r < L; ++r)
                          for (int s = 0; s < L; ++s)
                            forbid[r][s] |= single[i][j][r][k][s];
            int nor[64][6] = {};
            for (int d : masks)
              for (int r = 0; r < L; r++)
                if (d >> r & 1)
                  for (int s = 0; s < L; s++)
                    nor[d][s] |= forbid[r][s];
            for (auto [d, f] : pairs) {
              if (card[a] + card[b] + card[d] < 31 ||
                  card[a] + card[c] + card[f] < 31)
                continue;
              int ban = 0;
              for (int s = 0; s < L; ++s)
                if (f >> s & 1)
                  ban |= nor[d][s];
              m64 legal = avoid[ban] & ok & extendible[b][d] & extendible[c][f];
              while (legal) {
                int r = __builtin_ctzll(legal);
                legal ^= 1ull << r;
                if (card[b] + card[c] + card[r] < 31 ||
                    card[d] + card[f] + card[r] < 31)
                  continue;
                int full[4][4] = {{0, a, b, d},
                                  {neg[a], 0, c, f},
                                  {neg[b], neg[c], 0, r},
                                  {neg[d], neg[f], neg[r], 0}};
                T init = {a, b, d, c, f, r}, best = init;
                for (int u = 0; u < 4; u++)
                  for (int v = 0; v < 4; v++)
                    if (u != v)
                      for (int j = 0; j < e; j++)
                        if (scalar[j][full[u][v]] == a)
                          for (int w = 0; w < 4; ++w)
                            if (w != u && w != v) {
                              int z = 6 - u - v - w;
                              best = min(best, T{a, scalar[j][full[u][w]],
                                                 scalar[j][full[u][z]],
                                                 scalar[j][full[v][w]],
                                                 scalar[j][full[v][z]],
                                                 scalar[j][full[w][z]]});
                            }
                if (best == init)
                  out.insert(init);
              }
            }
          }
        }
      cerr << "e=" << e << " p=" << p << " n=" << out.size() << "\n";
      for (auto a : out) {
        cout << e << " " << p << " " << g;
        for (int x : a)
          cout << " " << x;
        cout << "\n";
      }
    }
}
