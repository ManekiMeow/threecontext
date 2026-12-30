#include <bits/stdc++.h>
using namespace std;
using i128 = __int128_t;
using i64 = long long;
constexpr i64 k = 1ll << 35;
constexpr int MAX = 400;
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
      assert(fabsl(A[i][j]) < 4000);
      L[i][j] = llroundl(k * A[i][j]);
    }
  // Check that k^2 X - LLt is strictly diagonally dominant with positive
  // diagonal. Entries of L <2^47; all sums of absolute values over both i,j
  // <=2^114.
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
    assert(d > 0 && d + 2 * w < 0);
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
    map<int, int> free;
    for (int i = 0; i < n; i++)
      for (int j = 0; j <= i; ++j) {
        auto [a, x] = V[i];
        auto [b, y] = V[j];
        if (i == j)
          X[i][j] = d;
        else if (edge(a, x, b, y))
          X[i][j] = w;
        else {
          int least = i * n + j;
          for (int t = 1; t < p; ++t)
            if (cl[t] == 0) {
              int r = I.at({a, t * x % p}), s = I.at({b, t * y % p});
              if (r < s)
                swap(r, s);
              least = min(least, r * n + s);
            }
          if (!free.count(least)) {
            int z;
            assert(row >> z);
            free[least] = z;
          }
          X[i][j] = free[least];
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
