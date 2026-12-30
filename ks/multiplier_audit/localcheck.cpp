#ifdef NDEBUG
#error Enable assertions to check these certificates
#endif
#include <bits/stdc++.h>
using namespace std;
using i128 = __int128_t;
using i64 = long long;
constexpr i64 k = 1ll << 35;
constexpr int MAX = 700;
long double A[MAX][MAX];
i64 L[MAX][MAX];
int X[MAX][MAX];
bool test(int n) {
  for (int i = 0; i < n; ++i)
    for (int j = 0; j <= i; ++j) {
      long double t = X[i][j];
      for (int u = 0; u < j; ++u)
        t -= A[i][u] * A[j][u];
      if (i == j) {
        t -= .001L;
        assert(t > 0);
        A[i][i] = sqrtl(t);
      } else
        A[i][j] = t / A[j][j];
      assert(fabsl(A[i][j]) < 12000);
      L[i][j] = llroundl(k * A[i][j]);
    }
  // Check that k^2 X - LLt is strictly diagonally dominant with positive
  // diagonal. Entries of L <2^49; all sums of absolute values over both i,j
  // <=2^120.
  for (int i = 0; i < n; ++i) {
    i128 T = 0;
    for (int j = 0; j < n; ++j) {
      assert(X[i][j] == X[j][i]);
      i128 y = i128(X[i][j]) * k * k;
      for (int u = 0; u <= min(i, j); ++u)
        y -= i128(L[i][u]) * L[j][u];
      T += j == i ? y : min(y, -y);
    }
    if (T <= 0)
      return false;
  }
  return true;
}
int main(int argc, char **argv) {
  assert(argc == 2);
  string s;
  int cnt = 0;
  set<vector<int>> known;
  ifstream f(argv[1]);
  assert(f.good());
  while (getline(f, s)) {
    istringstream row(s);
    vector<int> v;
    int a;
    while (row >> a)
      v.push_back(a);
    known.insert(v);
  }
  while (getline(cin, s)) {
    istringstream row(s);
    int p, e, g, part, w, d;
    row >> e >> p >> g;
    vector<int> raw{e, p, g};
    vector<int> cl(p, e);
    for (int i = 0, b = 1; i < p - 1; ++i, b = b * g % p)
      cl[b] = i % e;
    int mask[4][4] = {};
    for (int i = 0; i < 4; i++)
      for (int j = i + 1; j < 4; j++) {
        row >> mask[i][j];
        raw.push_back(mask[i][j]);
      }
    assert(known.erase(raw) == 1);
    auto edge = [&](int i, int x, int j, int y) {
      if (i > j) {
        swap(i, j);
        swap(x, y);
      }
      return (mask[i][j] >> cl[(y + p - x) % p]) & 1;
    };
    row >> part >> d >> w;
    assert(row && 0 <= part && part < 4 && d > 0 && d + 2LL * w < 0);
    vector<pair<int, int>> V;
    map<pair<int, int>, int> I;
    for (int j = 0; j < 4; j++)
      for (int x = 0; x < p; ++x)
        if (edge(part, 0, j, x)) {
          I[{j, x}] = V.size();
          V.push_back({j, x});
        }
    int n = V.size();
    assert(n > 0 && n <= MAX);
    // First encounter of a free unordered pair in row-major lower
    // triangular order determines its entire multiplier orbit.
    vector<vector<int>> maps;
    for (int t = 1; t < p; t++)
      if (cl[t] == 0) {
        vector<int> m;
        for (auto [b, u] : V)
          m.push_back(I.at({b, t * u % p}));
        maps.push_back(m);
      }
    vector<vector<bool>> filled(n, vector<bool>(n));
    for (int i = 0; i < n; ++i)
      for (int j = 0; j <= i; ++j) {
        auto [a, x] = V[i];
        auto [b, y] = V[j];
        if (i == j)
          X[i][j] = d;
        else if (edge(a, x, b, y))
          X[i][j] = w;
        else if (!filled[i][j]) {
          int z;
          assert(row >> z);
          assert(abs(1LL * z) <= d);
          for (auto &m : maps) {
            X[m[i]][m[j]] = X[m[j]][m[i]] = z;
            filled[m[i]][m[j]] = filled[m[j]][m[i]] = true;
          }
        }
        X[j][i] = X[i][j];
      }
    int z;
    assert(!(row >> z));
    assert(test(n));
    cnt++;
  }
  for (auto v : known) {
    for (int a : v)
      cout << a << " ";
    cout << "\n";
  }
  cerr << cnt << " checked\n";
}
