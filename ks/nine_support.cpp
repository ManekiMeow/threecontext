/*
   Enumerate the no-parallel-class nine-point supports of a prescribed maximum
   size. Uses integral counts only. Masks encode triples of points 0,...,8.
   Build with g++ -O3 -std=c++17 nine_support.cpp -o nine_support
   Run ./nine_support 25 > supports.txt
*/
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>

using namespace std;
using Mask = __uint128_t;
using Perm = array<int, 9>;
constexpr Mask point(int i) { return Mask(1) << i; }
int population(Mask a) { return __builtin_popcountll(a) + __builtin_popcountll(a >> 64); }
int first(Mask a) {
    assert(a != 0);
    return uint64_t(a) ? __builtin_ctzll(a) : 64 + __builtin_ctzll(a >> 64);
}
int move_points(int set, const Perm &p) {
    int result = 0;
    for (int i = 0; i < 9; ++i)
        if ((set >> i) & 1)
            result |= 1 << p[i];
    return result;
}
int triangle(int i, int j, int k) { return (1 << i) | (1 << j) | (1 << k); }

// Row reduction over the rationals using integral row operations.
// Every operand is checked before multiplication. Both products together
// are bounded by 2*10^16, so signed 64-bit arithmetic suffices.
using Row = array<int64_t, 32>;
struct Linear {
    int n;
    vector<Row> basis;
    vector<int> pivot;
    vector<bool> fixed;
    explicit Linear(int variables) : n(variables), fixed(n, false) { assert(n <= 30); }
    static void reduce(Row &v, const Row &u, int i, int n) {
        if (v[i] == 0)
            return;
        int64_t a = u[i], b = v[i], g = 0;
        for (int j = 0; j <= n; ++j) {
            v[j] = a * v[j] - b * u[j];
            g = gcd(g, v[j]);
        }
        if (g == 0)
            return;
        for (int j = 0; j <= n; ++j) {
            v[j] /= g;
            assert(abs(v[j]) <= 100000000);
        }
    }
    bool insert(Row v) {
        for (size_t j = 0; j < basis.size(); ++j)
            reduce(v, basis[j], pivot[j], n);
        int i = 0;
        while (i < n && v[i] == 0)
            ++i;
        if (i == n)
            return v[n] == 0;
        if (v[i] < 0)
            for (int j = 0; j <= n; ++j)
                v[j] *= -1;
        for (auto &u : basis)
            reduce(u, v, i, n);
        pivot.push_back(i);
        basis.push_back(v);
        fixed[i] = true;
        return true;
    }
    bool possible_weights() const {
        for (size_t j = 0; j < basis.size(); ++j) {
            auto &u = basis[j];
            int i = pivot[j];
            int64_t lo = u[n], hi = u[n];
            for (int k = 0; k < n; ++k)
                if (!fixed[k]) {
                    if (u[k] > 0)
                        lo -= u[k];
                    else
                        hi -= u[k];
                }
            if (hi <= 0 || lo > u[i])
                return false;
        }
        return true;
    }
};

struct Search {
    vector<int> full, edges, triples;
    vector<Mask> sets;
    using Action = array<int, 84>;
    vector<Action> all_actions, actions;
    int pivot, limit, extra;
    long long leaves = 0, passed = 0;
    int index[512] = {};
    Search(vector<int> f, int size, int v) : full(f), pivot(v) {
        sort(full.begin(), full.end());
        for (int s = 0; s < 512; ++s) {
            bool free = true;
            for (int t : full)
                if (population(s & t) >= 2)
                    free = false;
            if (!free)
                continue;
            if (population(s) == 2)
                edges.push_back(s);
            if (population(s) == 3) {
                index[s] = triples.size();
                triples.push_back(s);
            }
        }
        int n = triples.size();
        assert(n <= 84);
        limit = size - int(full.size());
        extra = 3 * limit - 2 * int(edges.size());
        sets.resize(edges.size());
        for (size_t i = 0; i < edges.size(); ++i)
            for (int j = 0; j < n; ++j)
                if ((triples[j] & edges[i]) == edges[i])
                    sets[i] |= point(j);
        Perm p;
        iota(p.begin(), p.end(), 0);
        do {
            if (p[pivot] != pivot)
                continue;
            bool preserves = true;
            for (int t : full)
                if (!binary_search(full.begin(), full.end(), move_points(t, p)))
                    preserves = false;
            if (!preserves)
                continue;
            Action a{};
            for (int j = 0; j < n; ++j)
                a[j] = index[move_points(triples[j], p)];
            all_actions.push_back(a);
        } while (next_permutation(p.begin(), p.end()));
    }
    Mask image(Mask S, const Action &p) const {
        Mask result = 0;
        for (; S; S &= S - 1)
            result |= point(p[first(S)]);
        return result;
    }
    void visit(Mask S) {
        for (auto &p : actions)
            if (image(S, p) < S)
                return;
        ++leaves;
        vector<int> selected;
        for (; S; S &= S - 1)
            selected.push_back(triples[first(S)]);
        int n = selected.size();
        Linear equations(n);
        for (int edge : edges) {
            Row row{};
            row[n] = 1;
            for (int j = 0; j < n; ++j)
                row[j] = ((selected[j] & edge) == edge);
            if (!equations.insert(row))
                return;
        }
        if (!equations.possible_weights())
            return;
        ++passed;
        cout << full.size();
        for (int t : full)
            cout << " " << t;
        for (int t : selected)
            cout << " " << t;
        cout << "\n";
    }
    void search(Mask S, Mask undecided) {
        const int room = limit - population(S);
        if (room < 0)
            return;
        int best = 10000, need = 0, left = extra;
        Mask W = 0;
        for (Mask pair : sets) {
            Mask available = pair & undecided;
            int k = 2 - population(pair & S);
            int a = population(available);
            if (k > a)
                return;
            left += min(k, 0);
            if (left < 0)
                return;
            if (a) {
                k = max(k, 0);
                if (k == a) {
                    search(S | available, undecided ^ available);
                    return;
                }
                if (k == 0 && (room == 0 || left == 0)) {
                    search(S, undecided ^ available);
                    return;
                }
                // Choose one unresolved pair. The score only orders the branches.
                int score = a * 16 + k;
                if (score < best) {
                    best = score;
                    need = k;
                    W = available;
                }
            }
        }
        if (W == 0) {
            visit(S);
            return;
        }
        int upper = min(room, need + left);
        for (Mask t = W;; t = (t - 1) & W) {
            int m = population(t);
            if (need <= m && m <= upper)
                search(S | t, undecided ^ W);
            if (!t)
                break;
        }
    }
    void run_link(Mask link, Mask rest) {
        actions.clear();
        for (const auto &p : all_actions) {
            Mask T = image(link, p);
            if (T < link)
                return;
            if (T == link)
                actions.push_back(p);
        }
        search(link, rest);
    }
    void solve() {
        Mask all = point(triples.size()) - 1, L = 0;
        for (size_t i = 0; i < triples.size(); ++i)
            if (triples[i] & (1 << pivot))
                L |= point(i);
        if (full.empty()) {
            // With 24 triples every pair occurs exactly twice. The link of
            // point 0 is a disjoint union of cycles on the other eight points.
            // This branch is used only at size 24.
            assert(pivot == 0 && limit == 24);
            for (int cut : {0, 3, 4}) {
                Mask S = 0;
                for (int i = 1; i <= 8; ++i) {
                    int j = i == cut ? 1 : (i == 8 ? cut + 1 : i + 1);
                    S |= point(index[triangle(0, i, j)]);
                }
                actions.clear();
                for (const auto &p : all_actions)
                    if (image(S, p) == S)
                        actions.push_back(p);
                search(S, all ^ L);
            }
        } else {
            // Fix a link up to relabellings preserving the full pattern and
            // its chosen pivot. All unresolved pairs at this pivot must be
            // covered at least twice, with total excess at most extra.
            assert(population(L) <= 15);
            for (Mask S = L;; S = (S - 1) & L) {
                int slack = extra;
                for (size_t i = 0; i < edges.size(); ++i)
                    if (edges[i] & (1 << pivot)) {
                        int k = population(sets[i] & S);
                        if (k < 2) {
                            slack = -1;
                            break;
                        }
                        slack -= k - 2;
                    }
                if (slack >= 0)
                    run_link(S, all ^ L);
                if (!S)
                    break;
            }
        }
        cerr << "pattern=";
        for (int t : full)
            cerr << t << ",";
        cerr << " checked=" << leaves << " passed=" << passed << endl;
    }
};
#ifndef NINE_LIBRARY
int main(int argc, char **argv) {
#ifdef NDEBUG
    return 2;
#endif
    assert(argc == 2 || argc == 3);
    int size = stoi(argv[1]);
    assert(size == 24 || size == 25);
    vector<vector<int>> patterns = {
        {}, {7}, {7, 25}, {7, 25, 42}, {7, 25, 97, 385}, {7, 25, 42, 52}};
    vector<int> pivot = {0, 0, 1, 2, 1, 0};
    // The F=0, s=25 case is excluded by the multiplicity inequality.
    for (int k = 0; k <= 5; ++k)
        if (argc == 2 || stoi(argv[2]) == k)
            Search(patterns[k], k == 0 ? 24 : size, pivot[k]).solve();
}
#endif
