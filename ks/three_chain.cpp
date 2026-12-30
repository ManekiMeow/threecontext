// Rooted support three with a second short support, using three_chain.md.
// g++ -O3 -std=c++20 three_chain.cpp -o three_chain && ./three_chain
#include <algorithm>
#include <array>
#include <bit>
#include <bitset>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;
#ifndef COLUMNS
#define COLUMNS 6
#endif
constexpr int K = COLUMNS, D = K + 3, M = 1 << D;
static_assert(K == 6 || K == 7);
constexpr int na = 3, nb = K, maskA = 7, maskB = M - 8;

using Z = int64_t;
using Bits = bitset<M>;
using Graph = array<int, 3>;

void check(bool ok) {
    if (!ok)
        throw logic_error("verification failure");
}

// Test the quotient by the two full rows. Each row has D-2 entries
// from {-1,0,1}, so every minor has modulus <= 8^4 < 32749.
struct Basis {
    int n = 0, pivot[D - 2]{}, row[D - 2][D - 2]{};
    bool add(int s) {
        constexpr int p = 32749;
        int v[D - 2];
        for (int j = 0; j < D - 2; ++j) {
            int k = j < na - 1 ? 0 : 1;
            v[j] = ((s >> (k + j)) & 1) - ((s >> (k ? D - 1 : na - 1)) & 1);
        }
        for (int i = 0; i < n; ++i) {
            int a = v[pivot[i]], b = row[i][pivot[i]];
            if (a)
                for (int j = 0; j < D - 2; ++j)
                    v[j] = (b * v[j] - a * row[i][j]) % p;
        }
        for (int i = 0; i < D - 2; ++i)
            if (v[i]) {
                copy(v, v + D - 2, row[n]);
                pivot[n++] = i;
                return true;
            }
        return false;
    }
};

// For m = 0 use ker(R). For m != 0 use the subspace U_m from the proof.
// The rows of u give an integer basis over the reals.
struct Space {
    int r = 0;
    int u[D][D]{};

    Space(int m, int n, const int *s) {
        Z a[D][D]{};
        for (int i = 0; i < n; ++i) {
            int t = i == 0 ? maskA : i == 1 ? maskB : s[i];
            for (int j = 0; j < D; ++j)
                if (!m || (m >> j & 1))
                    a[i][j] = ((t >> j) & 1) - ((t & m) && j < na);
        }
        int rank = 0, pivot[D], used = 0;
        constexpr Z cap = Z(1) << 25;
        for (int j = 0; j < D; ++j) {
            int p = rank;
            while (p < n && !a[p][j])
                ++p;
            if (p == n)
                continue;
            swap(a[p], a[rank]);
            for (int i = 0; i < n; ++i)
                if (i != rank && a[i][j]) {
                    Z x = a[rank][j], y = a[i][j], g = 0;
                    for (int k = 0; k < D; ++k) {
                        a[i][k] = a[i][k] * x - a[rank][k] * y;
                        check(abs(a[i][k]) <= cap);
                        g = gcd(g, a[i][k]);
                    }
                    if (g > 1)
                        for (Z &z : a[i])
                            z /= g;
                }
            pivot[rank++] = j;
            used |= 1 << j;
        }
        for (int j = 0; j < D; ++j)
            if (!((used >> j) & 1) && (!m || (m >> j & 1))) {
                Z h = 1;
                for (int i = 0; i < rank; ++i) {
                    h = lcm(h, abs(a[i][pivot[i]]));
                    check(h <= 1000);
                }
                u[r][j] = h;
                for (int i = 0; i < rank; ++i) {
                    Z v = -a[i][j] * (h / a[i][pivot[i]]);
                    check(abs(v) <= 1000);
                    u[r][pivot[i]] = v;
                }
                ++r;
            }
    }

    // Every actual coordinate and the sum over A must admit a nonzero value.
    bool possible(int m) const {
        int seen = 0;
        bool sum = false;
        for (int i = 0; i < r; ++i) {
            if (accumulate(u[i], u[i] + na, 0))
                sum = true;
            for (int j = 0; j < D; ++j)
                if (u[i][j])
                    seen |= 1 << j;
        }
        return sum && seen == m;
    }

    template <class T> void restrict_to(T M[D][D], T z[D][D]) const {
        for (int i = 0; i < r; ++i) {
            T a[D]{};
            for (int k = 0; k < D; ++k)
                if (u[i][k])
                    for (int j = 0; j < D; ++j)
                        a[j] += u[i][k] * M[k][j];
            for (int k = i; k < r; ++k)
                for (int j = 0; j < D; ++j)
                    z[i][k] += a[j] * u[k][j];
        }
    }

    // The integer test. Entries start bounded by 10^2 * 1000^2 * 10^6.
    // Fraction-free elimination computes successive leading minors.
    bool positive(Z M[D][D]) const {
        Z a[D][D]{};
        restrict_to(M, a);
        Z prev = 1;
        for (int p = 0; p < r; ++p) {
            Z s = a[p][p];
            if (s <= 0)
                return false;
            for (int i = p + 1; i < r; ++i)
                for (int j = i; j < r; ++j) {
                    __int128 z = (__int128)s * a[i][j] - (__int128)a[p][j] * a[p][i];
                    check(z % prev == 0);
                    z /= prev;
                    if (z > (Z(1) << 60) || z < -(Z(1) << 60))
                        return false;
                    a[i][j] = Z(z);
                }
            prev = s;
        }
        return true;
    }

    // Heuristic only. Find a direction on which to improve the candidate.
    bool direction(double M[D][D], double x[D], double tol) const {
        double a[D][D]{};
        restrict_to(M, a);
        for (int p = 0; p < r; ++p) {
            double h = a[p][p];
            if (h < tol) {
                double y[D]{};
                y[p] = 1;
                for (int i = p - 1; i >= 0; --i) {
                    for (int j = i + 1; j <= p; ++j)
                        y[i] -= a[i][j] * y[j];
                    y[i] /= a[i][i];
                }
                for (int i = 0; i <= p; ++i)
                    for (int j = 0; j < D; ++j)
                        x[j] += u[i][j] * y[i];
                return true;
            }
            for (int i = p + 1; i < r; ++i)
                for (int j = i; j < r; ++j)
                    a[i][j] -= a[p][j] * a[p][i] / h;
        }
        return false;
    }
};

struct Test {
    Graph g;
    int adj[D]{};
    vector<int> edges, rows;
    Bits profiles, sees[D], hit[M], blocks[3 * K][M], pass[M][M];
    int req[M][M]{}, suffix[M][3 * K]{};
    int s[D]{0, M - 1}, missed[D + 1][3 * K]{}, overlap[D + 1][3 * K]{}, ties[D + 1]{}, sym[M]{},
        split[M]{};
    vector<Space> U;
    long long nodes = 0, tried = 0;

    static int size(int v) { return popcount(unsigned(v)); }
    bool edge(int i, int j) const { return (adj[i] >> j) & 1; }

    bool verify(double M[D][D], int h) const {
        Z T[D][D]{};
        for (int i = 0; i < D; ++i)
            for (int j = i; j < D; ++j) {
                if (!(abs(M[i][j] * h) <= 499999))
                    return false;
                T[i][j] = T[j][i] = i == j ? 2 * llround(h * M[i][j]) : llround(2 * h * M[i][j]);
            }
        for (int e : edges) {
            int i = countr_zero(unsigned(e)), j = bit_width(unsigned(e)) - 1;
            T[i][j] = T[j][i] = -(T[i][i] + T[j][j]) / 2;
            check(T[i][i] + T[j][j] + 2 * T[i][j] == 0);
        }
        for (const Space &a : U)
            if (!a.positive(T))
                return false;
        return true;
    }

    // Search in the linear space T_ij = -(T_ii+T_jj)/2 on edges.
    // All decisions to discard cases use verify(), never the search tolerance.
    bool separator(double tol) const {
        double M[D][D]{};
        for (int it = 0; it < 200; ++it) {
            bool changed = false;
            for (const Space &a : U) {
                double x[D]{}, v[D];
                if (!a.direction(M, x, tol))
                    continue;
                changed = true;
                double b = 0, c = 0, d = 0;
                for (int i = 0; i < D; ++i) {
                    double t = 0;
                    for (int j = 0; j < D; ++j)
                        if (edge(i, j))
                            t += x[j];
                    v[i] = x[i] * (x[i] - t);
                    b += v[i] * M[i][i];
                    c += v[i] * v[i];
                    d += x[i] * x[i];
                }
                for (int i = 0; i < D; ++i)
                    for (int j = i + 1; j < D; ++j)
                        if (!edge(i, j)) {
                            double t = x[i] * x[j];
                            b += 2 * t * M[i][j];
                            c += 2 * t * t;
                        }
                if (!(c > 0))
                    return false;
                double scale = (d - b) / c;
                for (int i = 0; i < D; ++i)
                    M[i][i] += scale * v[i];
                for (int i = 0; i < D; ++i)
                    for (int j = i + 1; j < D; ++j)
                        M[i][j] = M[j][i] =
                            edge(i, j) ? -(M[i][i] + M[j][j]) / 2 : M[i][j] + scale * x[i] * x[j];
            }
            if (!changed) {
                for (int h = 4; h <= 4096; h *= 4)
                    if (verify(M, h))
                        return true;
                for (auto &row : M)
                    for (double &x : row)
                        x *= 0.5;
            }
        }
        return false;
    }

    bool needed(const Bits &q, int mask) const {
        for (int u = mask; u; u &= u - 1)
            if ((q & sees[countr_zero(unsigned(u))]).none())
                return false;
        return true;
    }

    // Test obligations between rows, also using 0 and M-1 to represent
    // constant 0 and constant 1.
    bool demand(const Bits &q, int n) const {
        if (!needed(q, M - 1))
            return false;
        for (int i = 2; i < n; ++i) {
            int t = s[i];
            for (int j = 0; j < i; ++j) {
                int v = s[j];
                if (!needed(q & (hit[t] ^ hit[v]), req[t][v]))
                    return false;
            }
        }
        return true;
    }

    // Each chosen row t must have a witness (e,m) missed only by t.
    // overlap[n][i] records coordinates in at least two rows missing edge i.
    bool minimal(const Bits &q, int n) const {
        for (int j = n - 1; j >= 2; --j) {
            int t = s[j];
            bool has = false;
            for (int i = 0; i < int(edges.size()); ++i)
                if (!(edges[i] & t) && (t & ~overlap[n][i])) {
                    int u = (missed[n][i] & ~t) | overlap[n][i];
                    if ((q & blocks[i][u] & hit[t]).any()) {
                        has = true;
                        break;
                    }
                }
            if (!has)
                return false;
        }
        return true;
    }

    void test(int n, Bits q) {
        if (!demand(q, n) || !minimal(q, n))
            return;
        U.clear();
        U.emplace_back(0, n, s);
        // For w contained in m with identical row bits, U_w is contained in U_m.
        Bits dominated;
        for (int m = M - 1; m > 0; --m)
            if (q[m] && !dominated[m]) {
                U.emplace_back(m, n, s);
                if (!U.back().possible(m)) {
                    U.pop_back();
                    q.reset(m);
                } else {
                    for (int w = (m - 1) & m; w; w = (w - 1) & m)
                        if (q[w]) {
                            bool ok = true;
                            for (int i = 2; i < n; i++)
                                if ((m & s[i]) && !(w & s[i])) {
                                    ok = false;
                                    break;
                                }
                            if (ok)
                                dominated.set(w);
                        }
                }
            }
        if (!demand(q, n) || !minimal(q, n))
            return;
        ++tried;
        check(separator(.02) || separator(.0001));
    }

    void visit(int n, int start, const Basis &base, Bits p) {
        ++nodes;
        Bits q = p;
        for (int i = 0; i < int(edges.size()); ++i)
            q &= ~blocks[i][missed[n][i]];
        test(n, q);
        if (n == D)
            return;
        for (int k = start; k < int(rows.size()); ++k) {
            int t = s[n] = rows[k];
            // Rows in one family are nested. A two-element A part occurs at most once.
            bool bad = false;
            for (int j = 2; j < n; j++)
                if (((t ^ s[j]) & 7) == 0 && (size(t & 7) == 2 || (s[j] & ~t))) {
                    bad = true;
                    break;
                }
            if (bad || (ties[n] & sym[t]))
                continue;
            ties[n + 1] = ties[n] & ~split[t];
            Bits next = p;
            for (int i = 0; i < n; ++i)
                next &= pass[t][s[i]];
            if (!needed(next, M - 1))
                continue;
            Basis enlarged = base;
            if (!enlarged.add(t))
                continue;
            Bits may = next;
            for (int i = 0; i < int(edges.size()); ++i) {
                int u = missed[n + 1][i] = missed[n][i] | ((t & edges[i]) ? 0 : t);
                overlap[n + 1][i] = overlap[n][i] | ((t & edges[i]) ? 0 : (missed[n][i] & t));
                may &= ~blocks[i][u | suffix[k + 1][i]];
            }
            if (demand(may, n + 1) && minimal(may, n + 1))
                visit(n + 1, k + 1, enlarged, next);
        }
    }

    void run(Graph graph) {
        g = graph;
        for (int i = 0; i < na; ++i)
            for (int j = na; j < D; ++j)
                if (g[i] >> (j - na) & 1) {
                    adj[i] |= 1 << j;
                    adj[j] |= 1 << i;
                    edges.push_back((1 << i) | (1 << j));
                }
        for (int m = 0; m < M; ++m)
            if ((m & maskA) && (m & maskB)) {
                profiles.set(m);
                for (int i = 0; i < D; ++i)
                    if (m >> i & 1)
                        sees[i].set(m);
                for (int t = 0; t < M; ++t)
                    if (m & t)
                        hit[t].set(m);
                for (int i = 0; i < int(edges.size()); ++i)
                    if ((m & edges[i]) == edges[i])
                        for (int t = 0; t < M; ++t)
                            if (!(m & t))
                                blocks[i][t].set(m);
            }
        for (int t = 1; t < M - 1; ++t) {
            if ((t & maskA) == maskA || (t & maskB) == maskB)
                continue;
            bool ok = true;
            for (int e : edges)
                if ((t & e) == e)
                    ok = false;
            if (ok)
                rows.push_back(t);
        }
        stable_sort(rows.begin(), rows.end(),
                    [](int a, int b) { return 8 * size(a) + (a & 7) < 8 * size(b) + (b & 7); });
        for (int i = int(rows.size()) - 1; i >= 0; --i)
            for (int j = 0; j < int(edges.size()); ++j)
                suffix[i][j] = suffix[i + 1][j] | ((rows[i] & edges[j]) ? 0 : rows[i]);

        auto both = rows;
        both.insert(both.end(), {0, M - 1, maskA, maskB});
        for (int t : both)
            for (int v : both) {
                auto pair_code = [&](int m) { return int(bool(m & t)) + 2 * int(bool(m & v)); };
                int possible = 0;
                for (int e : edges)
                    possible |= 1 << pair_code(e);
                for (int m = 0; m < M; ++m) {
                    if (!(possible >> pair_code(m) & 1))
                        continue;
                    if (t != M - 1 && v != M - 1 && (m & t) && (m & v) &&
                        size((m & t) ^ (m & v)) == 1)
                        continue;
                    pass[t][v].set(m);
                }
                for (int i = 0; i < D; ++i) {
                    int plus = 0, minus = 0;
                    for (int e : edges)
                        if (e >> i & 1) {
                            if (pair_code(e) == 1)
                                ++plus;
                            if (pair_code(e) == 2)
                                ++minus;
                        }
                    if (plus + minus == 1 || plus == size(adj[i]) || minus == size(adj[i]))
                        req[t][v] |= 1 << i;
                }
            }
        for (int t : rows)
            pass[t][0] &= pass[t][maskA] & pass[t][maskB];
        // Linked consecutive B vertices with identical A neighbourhoods
        // are ordered by their membership columns, with one first.
        for (int j = 3; j < D; j++)
            for (int i = j - 1; i >= 3; i--)
                if (adj[i] == adj[j]) {
                    int v = 1 << i;
                    ties[2] |= v;
                    for (int t : rows)
                        if (((t >> i) ^ (t >> j)) & 1) {
                            split[t] |= v;
                            if ((t >> j) & 1)
                                sym[t] |= v;
                        }
                    break;
                }
        visit(2, 0, Basis{}, profiles);
    }
};

using Cols = array<int, K>;
bool representative(Cols v) {
    array<int, 3> p{0, 1, 2};
    do {
        Cols other{};
        for (int i = 0; i < K; i++)
            for (int j = 0; j < 3; j++)
                if ((v[i] >> j) & 1)
                    other[i] |= 1 << p[j];
        sort(other.begin(), other.end());
        if (other < v)
            return false;
    } while (next_permutation(p.begin(), p.end()));
    return true;
}

void generate(vector<Graph> &all, Cols &v, int n) {
    if (n < K) {
        for (int t = n ? v[n - 1] : 1; t < 8; t++) {
            v[n] = t;
            generate(all, v, n + 1);
        }
        return;
    }
    if (!representative(v))
        return;
    Graph g{};
    for (int i = 0; i < K; i++)
        for (int j = 0; j < 3; j++)
            if (v[i] >> j & 1)
                g[j] |= 1 << i;
    for (int j = 0; j < 3; j++) {
        if (!g[j])
            return;
        if (has_single_bit(unsigned(g[j])) && !(g[j] & (g[(j + 1) % 3] | g[(j + 2) % 3])))
            return;
    }
    all.push_back(g);
}

int main() {
    vector<Graph> all;
    Cols v;
    generate(all, v, 0);
    int graphs = 0;
    long long nodes = 0, tried = 0;
    for (Graph g : all) {
        ++graphs;

        Test *t = new Test{};
        t->run(g);
        nodes += t->nodes;
        tried += t->tried;

        delete t;
    }
    cout << na << " x " << nb << ": " << graphs << " graphs, " << nodes << " families, " << tried
         << " separator tests, no exceptions" << endl;
}
