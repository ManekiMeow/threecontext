// Exhaustive dimension-eight check for eight.md. C++20 with 32-bit unsigned integers.
// U[i] bounds the possible contacts of i from above, L[i] from below.
// Every rejection uses an integer test. No external files or solvers.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <map>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace std;
using Mask = uint32_t;
using Rows = vector<Mask>;
constexpr Mask bit(int i) { return Mask(1) << i; }
constexpr Mask mask(int j) { return 255u << (8 * j); }
int size_of(Mask a) { return popcount(a); }
int first(Mask a) { return countr_zero(a); }
void check(bool v) {
    if (!v)
        throw logic_error("incomplete verification");
}
struct Members {
    Mask v;
    struct iterator {
        Mask r;
        void operator++() { r &= r - 1; }
        int operator*() { return first(r); }
        bool operator!=(iterator a) { return r != a.r; }
    };
    iterator begin() { return {v}; }
    iterator end() { return {0}; }
};
// A ray can miss at most four rays in one other cover and three in each of the others.
bool allowed_zeros(Mask zero, int i) {
    int a = 0;
    for (int j = 0; j < 4; j++)
        if (j != i) {
            int t = size_of(zero & mask(j));
            if (t > 4)
                return false;
            a += t == 4;
        }
    return a <= 1;
}
Rows with_covers(const Rows &f) {
    Rows a = f;
    for (int i = 0; i < 4; i++)
        a.push_back(mask(i));
    return a;
}
// Every minor of at most 18 rows is bounded by 8^9 < p.
bool independent(const Rows &rows) {
    check(rows.size() <= 18);
    constexpr int64_t p = 1000000007;
    int a[18][32]{}, pivot[18]{}, n = 0;
    for (Mask row : rows) {
        int *v = a[n];
        for (int j : Members{row})
            v[j] = 1;
        for (int i = 0; i < n; i++) {
            int64_t b = v[pivot[i]], c = a[i][pivot[i]];
            if (b)
                for (int j = 0; j < 32; j++)
                    v[j] = (c * v[j] - b * a[i][j]) % p;
        }
        int j = 0;
        while (j < 32 && !v[j])
            ++j;
        if (j == 32)
            return false;
        pivot[n++] = j;
    }
    return true;
}
using Transversal = array<int, 4>;
struct State {
    Mask U[32]{}, L[32]{};
    bool changed = false;
    void zero(int i, int j) {
        if (U[i] & bit(j)) {
            U[i] ^= bit(j);
            U[j] ^= bit(i);
            changed = true;
        }
    }
    void fill(int i, int j) {
        if (!(L[i] & bit(j))) {
            L[i] |= bit(j);
            L[j] |= bit(i);
            changed = true;
        }
    }
    // Saturation forces contacts, then expansions in each available
    // basis propagate zeros and contacts via common neighbours.
    bool close(const Rows &H) {
        do {
            changed = false;
            for (int i = 0; i < 32; i++) {
                if (L[i] & ~U[i] || !allowed_zeros(~U[i], i / 8))
                    return false;
                for (int k = 0; k < 4; k++)
                    if (k != i / 8) {
                        auto r = U[i] & mask(k);
                        check(r != 0);
                        if (!allowed_zeros(~U[i] | bit(first(r)), i / 8))
                            for (int j : Members{r})
                                fill(i, j);
                    }
                for (Mask a : H)
                    if (!(a & bit(i))) {
                        Mask t = U[i] & a;
                        if (size_of(t) < 2 || (size_of(t) < 4 && !(t & ~mask(first(t) / 8))))
                            return false;
                    }
            }
            for (int i = 0; i < 32; i++)
                for (int j = i + 1; j < 32; j++)
                    for (Mask a : H) {
                        if (a & (bit(i) | bit(j)))
                            continue;
                        Mask z = U[i] & U[j] & a;
                        if (!z)
                            zero(i, j);
                        else if (!(z & (z - 1))) {
                            int l = first(z);
                            if (L[i] & bit(j)) {
                                fill(i, l);
                                fill(j, l);
                            } else if (!(U[i] & bit(j))) {
                                if (L[i] & z)
                                    zero(j, l);
                                if (L[j] & z)
                                    zero(i, l);
                            }
                        }
                    }
        } while (changed);
        return true;
    }
};
State initial(const Rows &rows) {
    State a;
    for (int i = 0; i < 32; i++)
        a.U[i] = ~Mask(0), a.L[i] = bit(i);
    for (Mask row : rows)
        for (int x : Members{row})
            a.U[x] &= ~(row ^ bit(x));
    return a;
}
// Every edge between the two intersections would have to miss all K4 extensions.
bool forced_pair(const Rows &f, const State &a) {
    for (Mask r = 1; r < bit(int(f.size()) - 1); r++) {
        Mask x = ~Mask(0), y = ~Mask(0);
        for (int i = 0; i < int(f.size()); i++)
            (r & bit(i) ? x : y) &= f[i];
        if (x & y)
            return true;
        int q = size_of(x) + size_of(y) - 8;
        if (q > 0) {
            int cap = 0;
            for (int i : Members{x})
                cap += size_of(y & a.U[i]);
            if (cap < 9 * q)
                return true;
        }
    }
    return false;
}
// The canonical key retains all membership bits. Sort by piece and
// intersection counts, then try every order in a tied class.
using Key = array<array<int, 8>, 4>;
Key canonical(const Rows &f) {
    int n = f.size();
    vector<pair<array<int, 13>, int>> r;
    for (int i = 0; i < n; i++) {
        array<int, 13> s{};
        for (int j = 0; j < 4; j++)
            s[size_of(f[i] & mask(j))]++;
        for (int j = 0; j < n; j++)
            if (j != i)
                s[5 + size_of(f[i] & f[j])]++;
        r.push_back({s, i});
    }
    sort(r.begin(), r.end());
    vector<pair<int, int>> gr;
    for (int i = 0; i < n;) {
        int j = i + 1;
        while (j < n && r[i].first == r[j].first)
            j++;
        if (j > i + 1)
            gr.push_back({i, j});
        i = j;
    }
    Key best{};
    best[0][0] = 1 << 24;
    size_t p;
    do {
        Key a{};
        for (int i = 0; i < n; i++)
            for (int b : Members{f[r[i].second]})
                a[b / 8][b % 8] |= 1 << i;
        for (auto &row : a)
            sort(row.begin(), row.end());
        sort(a.begin(), a.end());
        if (a < best)
            best = a;
        p = 0;
        while (p < gr.size() &&
               !next_permutation(r.begin() + gr[p].first, r.begin() + gr[p].second))
            p++;
    } while (p < gr.size());
    return best;
}
using Families = map<Key, Rows>;
Rows shapes;
struct Extend {
    Families &out;
    Rows f;
    int n;
    Mask disjoint[15]{};
    State a;
    vector<Mask> choices[4][5];
    Extend(Families &o, const Rows &b, const State &st) : out(o), f(b), n(b.size()), a(st) {
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (!(f[i] & f[j]))
                    disjoint[i] |= bit(j);
        // Within one cover keep prefixes of each class of identical memberships.
        for (int j = 0; j < 4; j++) {
            Mask earlier[8]{};
            for (int x = 0; x < 8; x++)
                for (int y = 0; y < x; y++) {
                    bool same = true;
                    for (Mask r : f)
                        if (((r >> (8 * j + x)) ^ (r >> (8 * j + y))) & 1)
                            same = false;
                    if (same)
                        earlier[x] |= bit(y);
                }
            for (Mask u = 0; u < 256; u++)
                if (size_of(u) <= 4) {
                    bool ok = true;
                    for (int x : Members{u})
                        if (earlier[x] & ~u)
                            ok = false;
                    if (ok)
                        choices[j][size_of(u)].push_back(u << (8 * j));
                }
        }
    }
    void append(Mask x) {
        if (find(f.begin(), f.end(), x) != f.end())
            return;
        // The new blocker cannot be disjoint from two disjoint old ones.
        Mask missed = 0;
        for (int i = 0; i < n; i++) {
            if (!(f[i] & x)) {
                if (missed & disjoint[i])
                    return;
                missed |= bit(i);
            }
            if (size_of(f[i] & x) > 6)
                return;
        }
        // Only test consequences of forced orthogonalities here.
        // Expanding a ray in the other basis needs at least two terms
        // and at least four if they are all in a single cover.
        for (Mask y : f) {
            for (int i : Members{x & ~y}) {
                Mask r = a.U[i] & y & ~x;
                if (size_of(r) < 2 || (size_of(r) < 4 && !(r & ~mask(first(r) / 8))))
                    return;
            }
            for (int i : Members{y & ~x}) {
                Mask r = a.U[i] & x;
                if (size_of(r) < 2 || (size_of(r) < 4 && !(r & ~mask(first(r) / 8))))
                    return;
            }
        }
        f.push_back(x);
        // Larger lists benefit from testing row rank before canonicalization.
        if (n < 5 || independent(with_covers(f)))
            out.emplace(canonical(f), f);
        f.pop_back();
    }
    void rec(int j, Mask x, Mask shape) {
        if (j == 4) {
            append(x);
            return;
        }
        for (Mask t : choices[j][size_of(shape & mask(j))]) {
            Mask y = x | t;
            bool good = true;
            for (int i : Members{t})
                if (a.L[i] & x) {
                    good = false;
                    break;
                }
            if (!good)
                continue;
            for (int i : Members{y})
                if (!allowed_zeros(~a.U[i] | y, i / 8)) {
                    good = false;
                    break;
                }
            if (good)
                rec(j + 1, y, shape);
        }
    }
    void run() {
        for (Mask t : shapes)
            rec(0, 0, t);
    }
};
struct Verify {
    Rows f, H;
    Mask hit[32]{};
    vector<Transversal> options;

    using E = pair<int, int>;
    // Require each transversal hitting all the rows to have a zero.
    // Return -1 on contradiction, otherwise the number still undecided.
    int reduce(State &a, vector<E> *order = nullptr) {
        int priority[32][32]{}; // ordering heuristic only
        while (true) {
            if (!a.close(H))
                return -1;
            bool changed = false;
            int top = 0;
            for (auto &w : options) {
                int val = 0, X[6], Y[6];
                for (int i = 1; i < 4; i++)
                    for (int j = 0; j < i; j++) {
                        int x = w[i], y = w[j];
                        if (!(a.U[x] & bit(y)))
                            goto skip;
                        if (!(a.L[x] & bit(y))) {
                            X[val] = x;
                            Y[val] = y;
                            val++;
                        }
                    }
                if (!val)
                    return -1;
                if (val == 1) {
                    a.zero(X[0], Y[0]);
                    changed = true;
                } else if (!changed) {
                    top++;
                    if (order) {
                        int weight = 1 << (2 * (6 - val));
                        for (int i = 0; i < val; i++)
                            priority[X[i]][Y[i]] += weight;
                    }
                }
            skip:;
            }
            if (changed)
                continue;
            if (order) {
                for (int i = 0; i < 32; i++)
                    for (int j : Members{a.U[i] & ~a.L[i]})
                        if (priority[i][j])
                            order->push_back({i, j});
                sort(order->begin(), order->end(), [&](E i, E j) {
                    return priority[i.first][i.second] > priority[j.first][j.second];
                });
            }
            return top;
        }
    }
    // True means the branch has escaped the necessary tests. This must
    // never happen for a complete family in this verification.
    bool survives(State a) {
        while (true) {
            vector<E> order;
            int t = reduce(a, &order);
            if (t < 0)
                return 0;
            if (t == 0)
                return 1;
            // Try both values of individual contacts. Keep any forced
            // consequences and otherwise split on the most productive pair.
            int best = 0;
            State b0, b1;
            bool change = false;
            for (auto [x, y] : order) {
                if (!(a.U[x] & bit(y)) || (a.L[x] & bit(y)))
                    continue;
                State b = a, c = a;
                b.zero(x, y);
                c.fill(x, y);
                int left = reduce(b), right = reduce(c);
                if (left < 0 && right < 0)
                    return 0;
                if (left < 0 || right < 0) {
                    change = true;
                    a = (left < 0 ? c : b);
                    continue;
                }
                if (left == 0 || right == 0)
                    return 1;
                if (change)
                    continue;
                int u = 0, v = 0;
                for (int i = 0; i < 32; i++) {
                    u += size_of((b.L[i] ^ a.L[i]) | (b.U[i] ^ a.U[i]));
                    v += size_of((c.L[i] ^ a.L[i]) | (c.U[i] ^ a.U[i]));
                }
                int score = (u + 2) * (v + 2);
                if (score > best)
                    best = score, b0 = b, b1 = c;
            }
            if (change)
                continue;
            check(best > 0);
            return survives(b0) || survives(b1);
        }
    }
    void add(int i, Mask v, Mask done, Transversal &t, const State &a) {
        if (i == 4) {
            if (done == (1u << f.size()) - 1)
                options.push_back(t);
            return;
        }
        for (int x : Members{v & mask(i)}) {
            t[i] = x;
            add(i + 1, v & a.U[x], done | hit[x], t, a);
        }
    }
    bool run(const Rows &v, State q) {
        f = v;
        H = with_covers(f);
        for (int i = 0; i < int(f.size()); i++)
            for (int b : Members{f[i]})
                hit[b] |= bit(i);
        Transversal t{};
        add(0, ~0u, 0, t, q);
        return !survives(q);
    }
};
int main() {
    Families F;
    for (Mask choice = 0; choice < 625; choice++) {
        Mask t = choice, z = 0;
        int b = 0;
        for (int j = 0; j < 4; j++) {
            Mask v = t % 5;
            t /= 5;
            z |= (bit(v) - 1) << (j * 8);
            if (v)
                b++;
        }
        if (size_of(z) == 8 && b >= 3) {
            shapes.push_back(z);
            F.emplace(canonical(Rows{z}), Rows{z});
        }
    }
    // The stopping criterion is exhaustion. The array bound is checked
    // separately and never used to reject a family.
    for (int k = 1; !F.empty(); k++) {
        check(k <= 14);
        cerr << "rows " << k << " candidates " << F.size() << "\n";
        int live = 0, caps = 0, quick = 0;
        Families next;
        for (auto &[signature, v] : F) {
            Rows rows = with_covers(v);
            State a = initial(rows);
            if (!a.close(rows) || !independent(rows))
                continue;
            live++;
            if (k >= 4) {
                if (forced_pair(v, a))
                    caps++;
                else {
                    check(Verify().run(v, a));
                    quick++;
                }
            }
            Extend(next, v, a).run();
        }
        cerr << "live " << live << " caps " << caps << " searches " << quick << "\n";
        F.swap(next);
    }
    cout << "All dimension-eight families excluded.\n";
}
