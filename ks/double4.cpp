// Exhaust the rooted 4 x 4 and 3 x 5 patterns in double4.md.
// g++ -O3 -std=c++20 double4.cpp -o double4 && ./double4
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
using Z = int64_t;
using Bits = bitset<256>;
using Graph = array<int, 4>; // unused fourth row is zero for 3 x 5
int na, nb, maskA, maskB;

void check(bool ok) {
    if (!ok)
        throw logic_error("verification failure");
}

// Test the quotient by the two full rows. Each row has six entries
// from {-1,0,1}, so every minor has modulus <= 6^3 < 1009.
struct Basis {
    int n = 0, pivot[6]{}, row[6][6]{};
    bool add(int s) {
        constexpr int p = 1009;
        int v[6];
        for (int j = 0; j < 6; ++j) {
            int k = j < na - 1 ? 0 : 1;
            v[j] = ((s >> (k + j)) & 1) - ((s >> (k ? 7 : na - 1)) & 1);
        }
        for (int i = 0; i < n; ++i) {
            int a = v[pivot[i]], b = row[i][pivot[i]];
            if (a)
                for (int j = 0; j < 6; ++j)
                    v[j] = (b * v[j] - a * row[i][j]) % p;
        }
        for (int i = 0; i < 6; ++i)
            if (v[i]) {
                copy(v, v + 6, row[n]);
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
    int u[8][8]{};

    Space(int m, int n, const int *s) {
        Z a[8][8]{};
        for (int i = 0; i < n; ++i) {
            int t = i == 0 ? maskA : i == 1 ? maskB : s[i];
            for (int j = 0; j < 8; ++j)
                if (!m || (m >> j & 1))
                    a[i][j] = ((t >> j) & 1) - ((t & m) && j < na);
        }
        int rank = 0, pivot[8], used = 0;
        constexpr Z cap = Z(1) << 25;
        for (int j = 0; j < 8; ++j) {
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
                    for (int k = 0; k < 8; ++k) {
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
        for (int j = 0; j < 8; ++j)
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
            for (int j = 0; j < 8; ++j)
                if (u[i][j])
                    seen |= 1 << j;
        }
        return sum && seen == m;
    }

    template <class T> void restrict_to(T M[8][8], T z[8][8]) const {
        for (int i = 0; i < r; ++i) {
            T a[8]{};
            for (int k = 0; k < 8; ++k)
                if (u[i][k])
                    for (int j = 0; j < 8; ++j)
                        a[j] += u[i][k] * M[k][j];
            for (int k = i; k < r; ++k)
                for (int j = 0; j < 8; ++j)
                    z[i][k] += a[j] * u[k][j];
        }
    }

    // The integer test. Entries start bounded by 8^2 * 1000^2 * 10^6.
    // Fraction-free elimination computes successive leading minors.
    bool positive(Z M[8][8]) const {
        Z a[8][8]{};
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
    bool direction(double M[8][8], double x[8], double tol) const {
        double a[8][8]{};
        restrict_to(M, a);
        for (int p = 0; p < r; ++p) {
            double h = a[p][p];
            if (h < tol) {
                double y[8]{};
                y[p] = 1;
                for (int i = p - 1; i >= 0; --i) {
                    for (int j = i + 1; j <= p; ++j)
                        y[i] -= a[i][j] * y[j];
                    y[i] /= a[i][i];
                }
                for (int i = 0; i <= p; ++i)
                    for (int j = 0; j < 8; ++j)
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
    int adj[8]{};
    vector<int> edges, rows;
    Bits profiles, sees[8], hit[256], blocks[16][256], pass[256][256];
    int req[256][256]{}, suffix[256][16]{};
    int s[8]{0, 255}, missed[9][16]{};
    vector<Space> U;
    long long nodes = 0, tried = 0, exceptions = 0;

    static int size(int v) { return popcount(unsigned(v)); }
    bool edge(int i, int j) const { return (adj[i] >> j) & 1; }

    bool verify(double M[8][8], int h) const {
        Z T[8][8]{};
        for (int i = 0; i < 8; ++i)
            for (int j = i; j < 8; ++j) {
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
        double M[8][8]{};
        for (int it = 0; it < 200; ++it) {
            bool changed = false;
            for (const Space &a : U) {
                double x[8]{}, v[8];
                if (!a.direction(M, x, tol))
                    continue;
                changed = true;
                double b = 0, c = 0, d = 0;
                for (int i = 0; i < 8; ++i) {
                    double t = 0;
                    for (int j = 0; j < 8; ++j)
                        if (edge(i, j))
                            t += x[j];
                    v[i] = x[i] * (x[i] - t);
                    b += v[i] * M[i][i];
                    c += v[i] * v[i];
                    d += x[i] * x[i];
                }
                for (int i = 0; i < 8; ++i)
                    for (int j = i + 1; j < 8; ++j)
                        if (!edge(i, j)) {
                            double t = x[i] * x[j];
                            b += 2 * t * M[i][j];
                            c += 2 * t * t;
                        }
                if (!(c > 0))
                    return false;
                double scale = (d - b) / c;
                for (int i = 0; i < 8; ++i)
                    M[i][i] += scale * v[i];
                for (int i = 0; i < 8; ++i)
                    for (int j = i + 1; j < 8; ++j)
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

    // Only the two exceptional lists of the proof may survive, up to swapping
    // A with B. The three indexed A or B members in the written ordering
    // correspond to bits 1,2,4 or 32,64,128 in this program.
    void special(int n, const Bits &q) {
        check(na == 4);
        check(g == Graph{3, 5, 9, 14} || g == Graph{3, 5, 9, 15});
        int perm[8] = {5, 6, 7, 4, 3, 0, 1, 2};
        auto swap_AB = [&](int v) {
            int u = 0;
            for (int j = 0; j < 8; ++j)
                if (v >> j & 1)
                    u |= 1 << perm[j];
            return u;
        };
        bool reverse = find(s + 2, s + n, 193) == s + n;
        auto canon = [&](int v) { return reverse ? swap_AB(v) : v; };
        Bits chosen;
        for (int i = 2; i < n; ++i)
            chosen.set(canon(s[i]));
        for (int t : {193, 162, 100})
            check(chosen[t]);
        bool singleton = chosen[8];
        Bits allowed;
        if (singleton) {
            if (g[3] == 14)
                allowed.set(24);
            for (int m : {54, 85, 147})
                allowed.set(m);
            for (int m = 0; m < 256; ++m)
                if ((m & 8) && (m & 193) && (m & 162) && (m & 100))
                    allowed.set(m);
        } else {
            for (int m : {24, 27, 29, 30, 31, 54, 85, 124, 147, 186, 217, 248})
                allowed.set(m);
        }
        for (int m = 0; m < 256; ++m)
            if (q[m])
                check(allowed[canon(m)]);
        ++exceptions;
    }

    bool needed(const Bits &q, int mask) const {
        for (int u = mask; u; u &= u - 1)
            if ((q & sees[countr_zero(unsigned(u))]).none())
                return false;
        return true;
    }

    // Test obligations between rows, also using 0 and 255 to represent
    // constant 0 and constant 1.
    bool demand(const Bits &q, int n) const {
        if (!needed(q, 255))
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

    void test(int n, Bits q) {
        if (!demand(q, n))
            return;
        U.clear();
        U.emplace_back(0, n, s);
        for (int m = 0; m < 256; ++m)
            if (q[m]) {
                U.emplace_back(m, n, s);
                if (!U.back().possible(m)) {
                    U.pop_back();
                    q.reset(m);
                }
            }
        if (!demand(q, n))
            return;
        ++tried;
        if (!separator(.02) && !separator(.0001))
            special(n, q);
    }

    void visit(int n, int start, const Basis &base, Bits p) {
        ++nodes;
        Bits q = p;
        for (int i = 0; i < int(edges.size()); ++i)
            q &= ~blocks[i][missed[n][i]];
        test(n, q);
        if (n == 8)
            return;
        for (int k = start; k < int(rows.size()); ++k) {
            int t = s[n] = rows[k];
            Bits next = p;
            for (int i = 0; i < n; ++i)
                next &= pass[t][s[i]];
            if (!needed(next, 255))
                continue;
            Basis enlarged = base;
            if (!enlarged.add(t))
                continue;
            Bits may = next;
            for (int i = 0; i < int(edges.size()); ++i) {
                int u = missed[n + 1][i] = missed[n][i] | ((t & edges[i]) ? 0 : t);
                may &= ~blocks[i][u | suffix[k + 1][i]];
            }
            if (demand(may, n + 1))
                visit(n + 1, k + 1, enlarged, next);
        }
    }

    void run(Graph graph) {
        g = graph;
        for (int i = 0; i < na; ++i)
            for (int j = na; j < 8; ++j)
                if (g[i] >> (j - na) & 1) {
                    adj[i] |= 1 << j;
                    adj[j] |= 1 << i;
                    edges.push_back((1 << i) | (1 << j));
                }
        for (int m = 0; m < 256; ++m)
            if ((m & maskA) && (m & maskB)) {
                profiles.set(m);
                for (int i = 0; i < 8; ++i)
                    if (m >> i & 1)
                        sees[i].set(m);
                for (int t = 0; t < 256; ++t)
                    if (m & t)
                        hit[t].set(m);
                for (int i = 0; i < int(edges.size()); ++i)
                    if ((m & edges[i]) == edges[i])
                        for (int t = 0; t < 256; ++t)
                            if (!(m & t))
                                blocks[i][t].set(m);
            }
        for (int t = 1; t < 255; ++t) {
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
        for (int i = int(rows.size()) - 1; i >= 0; --i)
            for (int j = 0; j < int(edges.size()); ++j)
                suffix[i][j] = suffix[i + 1][j] | ((rows[i] & edges[j]) ? 0 : rows[i]);

        auto both = rows;
        both.insert(both.end(), {0, 255, maskA, maskB});
        for (int t : both)
            for (int v : both) {
                auto pair_code = [&](int m) { return int(bool(m & t)) + 2 * int(bool(m & v)); };
                int possible = 0;
                for (int e : edges)
                    possible |= 1 << pair_code(e);
                for (int m = 0; m < 256; ++m) {
                    if (!(possible >> pair_code(m) & 1))
                        continue;
                    if (t != 255 && v != 255 && (m & t) && (m & v) && size((m & t) ^ (m & v)) == 1)
                        continue;
                    pass[t][v].set(m);
                }
                for (int i = 0; i < 8; ++i) {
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
        visit(2, 0, Basis{}, profiles);
    }
};

Graph transpose(Graph g) {
    Graph h{};
    for (int i = 0; i < 4; ++i)
        for (int j = 0; j < 4; ++j)
            if (g[i] >> j & 1)
                h[j] |= 1 << i;
    return h;
}

bool representative(Graph g) {
    if (!is_sorted(g.begin(), g.begin() + na) || !g[0])
        return false;
    int seen = 0;
    for (int i = 0; i < na; ++i) {
        seen |= g[i];
        if (has_single_bit(unsigned(g[i]))) {
            bool shared = false;
            for (int j = 0; j < na; ++j)
                if (i != j && (g[i] & g[j]))
                    shared = true;
            if (!shared)
                return false; // isolated edge
        }
    }
    if (seen != (1 << nb) - 1)
        return false;
    for (int rev = 0; rev <= (na == nb); ++rev) {
        Graph h = rev ? transpose(g) : g;
        array<int, 5> p{0, 1, 2, 3, 4};
        do {
            Graph k{};
            for (int i = 0; i < na; ++i)
                for (int j = 0; j < nb; ++j)
                    if (h[i] >> j & 1)
                        k[i] |= 1 << p[j];
            if (na == 3)
                sort(k.begin(), k.begin() + 3);
            else
                sort(k.begin(), k.end());
            if (k < g)
                return false;
        } while (next_permutation(p.begin(), p.begin() + nb));
    }
    return true;
}

void run(int a) {
    check(a == 3 || a == 4);
    na = a;
    nb = 8 - a;
    maskA = (1 << na) - 1;
    maskB = 255 ^ maskA;
    int graphs = 0;
    long long nodes = 0, tried = 0, exceptions = 0;
    for (int k = 0; k < (1 << (na * nb)); ++k) {
        Graph g{};
        for (int i = 0; i < na; ++i)
            g[i] = (k >> (i * nb)) & ((1 << nb) - 1);
        if (!representative(g))
            continue;
        ++graphs;
        Test *t = new Test{};
        t->run(g);
        nodes += t->nodes;
        tried += t->tried;
        exceptions += t->exceptions;
        delete t;
    }
    cout << na << " x " << nb << ": " << graphs << " graphs, " << nodes << " families, " << tried
         << " separator tests, " << exceptions << " exceptional families" << endl;
    if (na == 3)
        check(graphs == 83 && nodes == 20583169 && tried == 1038427 && !exceptions);
    else
        check(graphs == 101 && nodes == 18866483 && tried == 1221965 && exceptions == 12);
}

int main() {
    run(3);
    run(4);
}
