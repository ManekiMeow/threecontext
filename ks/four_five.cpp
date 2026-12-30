// Four and five positive rays in two covers. See four_five.md.
// g++ -O3 -march=native -std=c++20 four_five.cpp -o four_five && ./four_five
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
constexpr int K = 5, D = 9, M = 1 << D;
constexpr int na = 4, nb = K, maskA = 15, maskB = M - 16;
using Z = int64_t;
using Bits = bitset<M>;
using Graph = array<int, 4>;

void check(bool ok) {
    if (!ok)
        throw logic_error("verification failure");
}

// Test the quotient by the two full rows. Each row has D-2 entries
// from {-1,0,1}, so every minor has modulus <= 7^(7/2) < 32749.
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

    // With inactive=true, impose the homogeneous row equations on
    // coordinates restricted to the given mask.
    Space() = default;
    Space(int m, int n, const int *s, bool inactive = false) {
        Z a[D][D]{};
        for (int i = 0; i < n; ++i) {
            int t = i == 0 ? maskA : i == 1 ? maskB : s[i];
            for (int j = 0; j < D; ++j)
                if (!m || (m >> j & 1))
                    a[i][j] = ((t >> j) & 1) - ((t & m) && j < na && !inactive);
        }
        int rank = 0, pivot[D], used = 0;
        constexpr Z cap = Z(1) << 25;
        for (int j = 0; j < D; ++j) {
            int p = rank;
            while (p < n && !a[p][j])
                ++p;
            if (p == n)
                continue;
            if (p != rank)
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

    // The integer test. Entries start bounded by 9^2 * 1000^2 * 10^6.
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

// Include the four covers and one actual basis per further row.
// The first four bits mark A, B, C, D. The remaining bits mark these bases.
// Each term pairs a membership pattern with its real coefficient subspace.
struct Complete {
    static constexpr int KMAX = D + 2;
    struct Term {
        int places;
        Space space;
    };
    vector<Term> G;
    int k;
    using FMat = double[D][D];
    using IMat = Z[D][D];
    Complete(int n, const int *s, const int *adj, const Bits &q) : k(n + 2) {
        // Positive A and B rays. Incident edges give a basis.
        for (int i = 0; i < D; i++) {
            int tie = 1 << (i >= na);
            for (int j = 2; j < n; j++)
                if (s[j] >> i & 1)
                    tie |= 1 << (j + 2);
            Space F;
            for (int j = 0; j < D; j++)
                if (adj[i] >> j & 1) {
                    F.u[F.r][i] = F.u[F.r][j] = 1;
                    ++F.r;
                }
            G.push_back({tie, F});
        }
        // The root w. Use a spanning tree of the complete bipartite graph.
        Space H;
        for (int i = 0; i < na; i++) {
            H.u[H.r][i] = H.u[H.r][na] = 1;
            ++H.r;
        }
        for (int i = na + 1; i < D; i++) {
            H.u[H.r][i] = H.u[H.r][0] = 1;
            ++H.r;
        }
        G.push_back({8, H});
        // Positive C rays. Skip subspaces contained in one already tested
        // for the same selected bases.
        Bits skip;
        for (int m = M - 1; m > 0; --m)
            if (q[m] && !skip[m]) {
                int k = 4;
                for (int j = 2; j < n; j++)
                    if (!(m & s[j]))
                        k |= 1 << (j + 2);
                G.push_back({k, Space(m, n, s)});
                for (int w = (m - 1) & m; w; w = (w - 1) & m)
                    if (q[w]) {
                        bool ok = true;
                        for (int j = 2; j < n; j++)
                            if ((m & s[j]) && !(w & s[j])) {
                                ok = false;
                                break;
                            }
                        if (ok)
                            skip.set(w);
                    }
            }
        // Zero-weight rays for all possible subsets of selected bases.
        // On C these rays also annihilate the sums for all rows.
        for (int h = 0; h < (1 << (n - 2)); h++)
            for (int i = 0; i < 4; i++) {
                int labels = (h << 4) | (1 << i);
                int allow = M - 1;
                if (i == 0)
                    allow = maskB;
                if (i == 1)
                    allow = maskA;
                for (int j = 2; j < n; j++)
                    if (h >> (j - 2) & 1)
                        allow &= ~s[j];
                if (!allow)
                    continue;
                Space F(allow, i == 2 ? n : 2, s, true);
                if (F.r)
                    G.push_back({labels, F});
            }
    }

    // Round all but one matrix, setting the last to minus their sum.
    // Certify positive definiteness by rounding Schur complements down
    // in the positive semidefinite order, as explained in the proof.
    bool verify(FMat *T, int scale) const {
        IMat S[KMAX]{};
        for (int t = 0; t < k - 1; t++) {
            for (int i = 0; i < D; i++)
                for (int j = 0; j < D; j++) {
                    double v = scale * T[t][i][j];
                    if (!(abs(v) <= 1e8))
                        return false;
                    S[t][i][j] = llround(v);
                    S[k - 1][i][j] -= S[t][i][j];
                }
        }
        for (auto &[which, U] : G) {
            IMat A{}, B{};
            for (int t = 0; t < k; t++)
                if (which >> t & 1)
                    for (int i = 0; i < D; i++)
                        for (int j = 0; j < D; j++)
                            A[i][j] += S[t][i][j];
            U.restrict_to(A, B);
            for (int p = 0; p < U.r; p++) {
                Z x = B[p][p];
                if (x <= 0)
                    return false;
                for (int i = p + 1; i < U.r; i++)
                    for (int j = i; j < U.r; j++) {
                        __int128 z = (__int128)B[i][j] - (__int128)B[p][i] * B[p][j] / x;
                        if (i == j)
                            z -= U.r;
                        if (z > (Z(1) << 60) || z < -(Z(1) << 60))
                            return false;
                        B[i][j] = Z(z);
                    }
            }
        }
        return true;
    }
    // Floating point proposes separating matrices. The update projects a
    // direction xx^T to the space of tuples with sum zero.
    int search(double tol = .02, int steps = 5000) const {
        FMat T[KMAX]{};
        for (int it = 0; it < steps; it++) {
            bool changed = false;
            for (auto &[which, U] : G) {
                FMat A{};
                for (int t = 0; t < k; t++)
                    if (which >> t & 1)
                        for (int i = 0; i < D; i++)
                            for (int j = 0; j < D; j++)
                                A[i][j] += T[t][i][j];
                double x[D]{};
                if (!U.direction(A, x, tol))
                    continue;
                changed = true;
                double b = 0, c = 0;
                for (int i = 0; i < D; i++) {
                    c += x[i] * x[i];
                    for (int j = 0; j < D; j++)
                        b += x[i] * A[i][j] * x[j];
                }
                int m = popcount(unsigned(which));
                double alpha = (c - b) / (c * c * m * (k - m));
                for (int t = 0; t < k; t++) {
                    double scale = alpha * (((which >> t) & 1) * k - m);
                    for (int i = 0; i < D; i++)
                        for (int j = i; j < D; j++)
                            T[t][i][j] = T[t][j][i] = T[t][i][j] + scale * x[i] * x[j];
                }
            }
            if (!changed) {
                if (verify(T, 256) || verify(T, 65536) || verify(T, 1024 * 1024))
                    return it + 1;
                for (auto &A : T)
                    for (auto &u : A)
                        for (double &y : u)
                            y *= .5;
            }
        }
        return 0;
    }
};

struct Test {
    int adj[D]{};
    vector<int> edges, rows;
    Bits profiles, sees[D], hit[M], blocks[4 * K][M], pass[M][M];
    int req[M][M]{};
    int s[D]{0, M - 1}, missed[D + 1][4 * K]{}, overlap[D + 1][4 * K]{};
    vector<Space> U;
    long long stage2 = 0, nodes = 0, tried = 0;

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

    // Each selected nonfull row must admit a witness missed only by it.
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
        if (!separator(.02) && !separator(.0001)) {
            ++stage2;
            Complete joint(n, s, adj, q);
            check(joint.search());
        }
    }

    vector<array<int, M>> autos;
    // A least family under graph automorphisms has every prefix least too.
    bool canonical(int n) const {
        for (auto &permutation : autos) {
            int sorted[D]{};
            for (int i = 2; i < n; i++) {
                int t = permutation[s[i]], j = i;
                while (j > 2 && order[t] < order[sorted[j - 1]]) {
                    sorted[j] = sorted[j - 1];
                    --j;
                }
                sorted[j] = t;
            }
            for (int i = 2; i < n; i++)
                if (sorted[i] != s[i]) {
                    if (order[sorted[i]] < order[s[i]])
                        return false;
                    break;
                }
        }
        return true;
    }
    int order[M]{};
    Bits blocked[M][4 * K];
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
            Bits next = p;
            for (int i = 0; i < n; ++i)
                next &= pass[t][s[i]];
            if (!needed(next, M - 1))
                continue;
            Bits may = next;
            for (int i = 0; i < int(edges.size()); ++i) {
                int u = missed[n + 1][i] = missed[n][i] | ((t & edges[i]) ? 0 : t);
                overlap[n + 1][i] = overlap[n][i] | ((t & edges[i]) ? 0 : (missed[n][i] & t));
                may &= ~(blocks[i][u] & blocked[t][i]);
            }
            if (!demand(may, n + 1) || !minimal(may, n + 1))
                continue;
            if (!canonical(n + 1))
                continue;
            Basis enlarged = base;
            if (!enlarged.add(t))
                continue;
            visit(n + 1, k + 1, enlarged, may);
        }
    }

    void run(Graph graph) {
        Graph g = graph;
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
        stable_sort(rows.begin(), rows.end(), [](int a, int b) { return size(a) < size(b); });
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
                    if (t != M - 1 && v != M - 1 && (m & t) && (m & v) && size((m & t) ^ (m & v)) == 1)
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
        // For each edge, find masks that a later compatible row can hit
        // while missing the edge. Masks outside this set need an earlier hit.
        for (int i = 0; i < int(rows.size()); i++) {
            int t = rows[i];
            order[t] = i;
            Bits reach;
            for (int j = 0; j < int(edges.size()); j++) {
                reach.reset();
                for (int l = i + 1; l < int(rows.size()); l++) {
                    int v = rows[l];
                    if (!(v & edges[j]))
                        reach |= (pass[v][t] & hit[v] & pass[v][0]);
                }
                blocked[t][j] = ~reach;
            }
        }
        array<int, D> sigma;
        iota(sigma.begin(), sigma.end(), 0);
        bool original = true;
        do {
            do {
                if (original) {
                    original = false;
                    continue;
                }
                bool valid = true;
                for (int i = 0; i < na && valid; i++)
                    for (int j = na; j < D; j++)
                        if (edge(i, j) != edge(sigma[i], sigma[j])) {
                            valid = false;
                            break;
                        }
                if (!valid)
                    continue;
                array<int, M> a{};
                for (int m = 1; m < M; m++) {
                    int l = countr_zero(unsigned(m));
                    a[m] = a[m ^ (1 << l)] | (1 << sigma[l]);
                }
                autos.push_back(a);
            } while (next_permutation(sigma.begin() + na, sigma.end()));
        } while (next_permutation(sigma.begin(), sigma.begin() + na));
        visit(2, 0, Basis{}, profiles);
    }
};

using Columns = array<int, K>;
bool representative(Columns c) {
    array<int, na> p{};
    iota(p.begin(), p.end(), 0);
    do {
        Columns z{};
        for (int i = 0; i < K; i++)
            for (int j = 0; j < na; j++)
                if ((c[i] >> j) & 1)
                    z[i] |= 1 << p[j];
        sort(z.begin(), z.end());
        if (z < c)
            return false;
    } while (next_permutation(p.begin(), p.end()));
    return true;
}

void generate(vector<Graph> &all, Columns &v, int n) {
    if (n < K) {
        for (int t = n ? v[n - 1] : 1; t <= maskA; t++) {
            v[n] = t;
            generate(all, v, n + 1);
        }
        return;
    }
    if (!representative(v))
        return;
    Graph g{};
    for (int i = 0; i < K; i++)
        for (int j = 0; j < na; j++)
            if (v[i] >> j & 1)
                g[j] |= 1 << i;
    for (int j = 0; j < na; j++) {
        if (!g[j])
            return;
        if (has_single_bit(unsigned(g[j])) && v[countr_zero(unsigned(g[j]))] == (1 << j))
            return;
    }
    all.push_back(g);
}

int main() {
    vector<Graph> all;
    Columns c{};
    generate(all, c, 0);
    check(all.size() == 591);
    long long nodes = 0, tried = 0, second = 0;
    for (Graph g : all) {
        Test *t = new Test{};
        t->run(g);
        nodes += t->nodes;
        tried += t->tried;
        second += t->stage2;
        delete t;
    }
    cout << "4 x 5: " << all.size() << " graphs, " << nodes << " families, " << tried << " separator tests, "
         << second << " joint tests, no exceptions" << endl;
}
