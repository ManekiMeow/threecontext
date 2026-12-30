// Four disjoint covering bases in dimension nine. See nine.md. C++20.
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
using Mask = uint64_t;
using Rows = vector<Mask>;
constexpr Mask bit(int i) { return Mask(1) << i; }
constexpr Mask mask(int j) { return 511ull << (9 * j); }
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
// At most five zeros in one other cover, at most eight in any two.
bool allowed_zeros(Mask zero, int i) {
    int a[3]{}, r = 0;
    for (int j = 0; j < 4; j++)
        if (j != i)
            a[r++] = size_of(zero & mask(j));
    int u = a[0] + a[1] + a[2] - min({a[0], a[1], a[2]});
    return u <= 8 && max({a[0], a[1], a[2]}) <= 5;
}
// At six blockers, a triply used ray needs five contacts in each other cover.
bool high(Mask positive, int i) {
    for (int j = 0; j < 4; j++)
        if (i / 9 != j && size_of(positive & mask(j)) < 5)
            return false;
    return true;
}
bool good(Mask triple, const Mask *U) {
    for (int x : Members{triple})
        if (!high(U[x], x))
            return false;
    return true;
}
Rows with_covers(const Rows &f) {
    Rows a = f;
    for (int i = 0; i < 4; i++)
        a.push_back(mask(i));
    return a;
}
// Every minor of at most 18 rows is bounded by 9^9 < p.
bool independent(const Rows &rows) {
    check(rows.size() <= 18);
    constexpr int64_t p = 1000000007;
    int a[18][36]{}, pivot[18]{}, n = 0;
    for (Mask row : rows) {
        int *v = a[n];
        for (int j : Members{row})
            v[j] = 1;
        for (int i = 0; i < n; i++) {
            int64_t b = v[pivot[i]], c = a[i][pivot[i]];
            if (b)
                for (int j = 0; j < 36; j++)
                    v[j] = (c * v[j] - b * a[i][j]) % p;
        }
        int j = 0;
        while (j < 36 && !v[j])
            ++j;
        if (j == 36)
            return false;
        pivot[n++] = j;
    }
    return true;
}
using Transversal = array<int, 4>;
struct State {
    Mask U[36]{}, L[36]{};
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
    bool six = false; // true only when assuming exactly six blockers
    bool close(const Rows &H) {
        Mask one = 0, two = 0, three = 0;
        if (six)
            for (int i = 0; i < int(H.size()) - 4; i++) {
                if (H[i] & three)
                    return false;
                three |= H[i] & two;
                two |= H[i] & one;
                one |= H[i];
            }
        do {
            changed = false;
            if (!good(three, U))
                return false;
            for (int i = 0; i < 36; i++) {
                if (L[i] & ~U[i] || !allowed_zeros(~U[i], i / 9))
                    return false;
                for (int k = 0; k < 4; k++)
                    if (k != i / 9) {
                        auto r = U[i] & mask(k);
                        check(r != 0);
                        if (!allowed_zeros(~U[i] | bit(first(r)), i / 9) ||
                            ((three & bit(i)) && size_of(r) == 5))
                            for (int j : Members{r})
                                fill(i, j);
                    }
                for (Mask a : H)
                    if (!(a & bit(i))) {
                        Mask t = U[i] & a;
                        // A mixed row missing a triple must see it from two covers.
                        if ((three & bit(i)) && t && !(t & ~mask(first(t) / 9)) &&
                            (a & ~mask(first(t) / 9)))
                            return false;
                        // Subtract the expansions of i in a and b.
                        for (Mask b : H)
                            if (a != b && !(b & bit(i)) && (a & b)) {
                                Mask Q = t & ~b;
                                if (!Q) {
                                    for (int z : Members{U[i] & b & ~a})
                                        zero(i, z);
                                } else if (has_single_bit(Q)) {
                                    int z = first(Q);
                                    if (L[i] & Q)
                                        for (int y : Members{U[z] & b & ~U[i]})
                                            zero(z, y);
                                    if (L[z] & b & ~U[i])
                                        zero(i, z);
                                }
                            }
                        if (size_of(t) < 2 || (size_of(t) < 4 && !(t & ~mask(first(t) / 9))))
                            return false;
                    }
            }
            for (int i = 0; i < 36; i++)
                for (int j = i + 1; j < 36; j++)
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
    for (int i = 0; i < 36; i++)
        a.U[i] = (bit(36) - 1), a.L[i] = bit(i);
    for (Mask row : rows)
        for (int x : Members{row})
            a.U[x] &= ~(row ^ bit(x));
    return a;
}
using Key = array<array<int, 9>, 4>;
Key canonical(const Rows &f) {
    check(f.size() <= 14);
    int n = f.size();
    vector<pair<array<int, 18>, int>> r;
    for (int i = 0; i < n; i++) {
        array<int, 18> s{};
        for (int j = 0; j < 4; j++)
            s[size_of(f[i] & mask(j))]++;
        for (int j = 0; j < n; j++)
            if (j != i)
                s[8 + size_of(f[i] & f[j])]++;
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
                a[b / 9][b % 9] |= 1 << i;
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
struct Counts {
    Mask used = 0, twice = 0, triple = 0;
    void add(Mask m) {
        triple |= twice & m;
        twice |= used & m;
        used |= m;
    }
    Counts(const Rows &rows) {
        for (Mask m : rows)
            add(m);
    }
    bool omitted_pair(const State &a) const {
        for (int i : Members{triple}) {
            Mask w = a.U[i] & ~used;
            bool ok = false;
            for (int j : Members{w})
                if (a.U[j] & w & ~bit(j)) {
                    ok = true;
                    break;
                }
            if (!ok)
                return false;
        }
        return true;
    }
};
// First three blockers have a common ray. Four allows all larger
// multiplicities. In Two and One no ray may occur more than three times.
// Crossing and Seventh are the two special searches with disjoint label triples.
enum Mode { Start, Four, Two, One, Crossing, Seventh };
struct Extend {
    Mode mode;
    Counts count;
    Mask avoid = 0, first_union = 0;
    int max_crossing = 9;
    Families &out;
    Rows f;
    int n;
    Mask disjoint[15]{};
    State a;
    vector<Mask> choices[4][7];
    Extend(Families &o, const Rows &b, const State &st, Mode m)
        : mode(m), count(b), out(o), f(b), n(b.size()), a(st) {
        avoid = mode == Four ? 0 : count.triple;
        if (mode == Seventh)
            avoid = count.twice;
        if (mode == Crossing) {
            first_union = f[0] | f[1] | f[2];
            // Only 4 & 5 can extend to a second triple of labels.
            avoid = count.twice;
            if (n == 5)
                avoid &= ~(f[3] & f[4]);
            for (int i = 3; i < n; i++)
                max_crossing = min(max_crossing, size_of(first_union & f[i]));
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++)
                if (!(f[i] & f[j]))
                    disjoint[i] |= bit(j);
        // Within one cover keep prefixes of each class of identical memberships.
        for (int j = 0; j < 4; j++) {
            Mask earlier[9]{};
            for (int x = 0; x < 9; x++)
                for (int y = 0; y < x; y++) {
                    bool same = true;
                    for (Mask r : f)
                        if (((r >> (9 * j + x)) ^ (r >> (9 * j + y))) & 1)
                            same = false;
                    if (same)
                        earlier[x] |= bit(y);
                }
            for (Mask u = 0; u < 512; u++)
                if (size_of(u) <= 5 && !((u << (9 * j)) & avoid)) {
                    bool ok = true;
                    for (int x : Members{u})
                        if (earlier[x] & ~u)
                            ok = false;
                    if (ok)
                        choices[j][size_of(u)].push_back(u << (9 * j));
                }
        }
    }
    void append(Mask x) {
        if (n == 1 && !(x & f[0]))
            return;
        if (n == 2 && !(x & count.twice))
            return;
        if (mode == Four && n == 3 && !(x & count.triple))
            return;
        if (mode == Two && n == 3 && !(x & count.twice))
            return;
        if (mode == Crossing) {
            if (n == 3 && !(x & first_union))
                return;
            if (n == 4 && !(x & f[3]))
                return;
            if (n == 5 && !(x & f[3] & f[4]))
                return;
        }
        if (mode == One) {
            if (n == 3 && (!(x & count.used) || (x & count.twice)))
                return;
            if (n == 4 && !(x & f[3] & (f[0] | f[1] | f[2])))
                return;
            // No two distinct realized triples may have two labels in common.
            for (int i = 0; i < n; i++) {
                Mask z = x & f[i] & count.twice;
                if (!z)
                    continue;
                bool ok = false;
                for (int j = 0; j < n; j++)
                    if (i != j && !(z & ~f[j]) && !(f[i] & f[j] & count.triple))
                        ok = true;
                if (!ok)
                    return;
            }
        }
        // Three rows with nine or more rays used at least twice
        // are impossible in a shortest list.
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++)
                if (size_of((f[i] & f[j]) | ((f[i] | f[j]) & x)) >= 9)
                    return;
        if (mode == Crossing) {
            for (int i : Members{x & count.twice})
                if (!high(a.U[i] & ~x, i))
                    return;
            for (int i : Members{count.triple}) {
                Mask r = a.U[i] & x;
                if (!r || !(r & ~mask(first(r) / 9)))
                    return;
            }
            Counts extended = count;
            extended.add(x);
            if (n >= 4) {
                Mask possible = n == 4 ? extended.twice : extended.triple;
                if (!(possible & ~x))
                    return;
                for (Mask z : f)
                    if (!(possible & ~z))
                        return;
            }
            if (!extended.omitted_pair(a))
                return;
        }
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
            if (size_of(f[i] & x) > 7)
                return;
        }
        // Only test consequences of forced orthogonalities here.
        // Expanding a ray in the other basis needs at least two terms
        // and at least four if they are all in a single cover.
        for (Mask y : f) {
            for (int i : Members{x & ~y}) {
                Mask r = a.U[i] & y & ~x;
                if (size_of(r) < 2 || (size_of(r) < 4 && !(r & ~mask(first(r) / 9))))
                    return;
            }
            for (int i : Members{y & ~x}) {
                Mask r = a.U[i] & x;
                if (size_of(r) < 2 || (size_of(r) < 4 && !(r & ~mask(first(r) / 9))))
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
            if (size_of(y & first_union) > max_crossing)
                continue;
            bool good = true;
            for (int i : Members{t})
                if (a.L[i] & x) {
                    good = false;
                    break;
                }
            if (!good)
                continue;
            for (int i : Members{y})
                if (!allowed_zeros(~a.U[i] | y, i / 9)) {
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
    Mask hit[36]{};
    vector<Transversal> options;

    using E = pair<int, int>;
    // Require each transversal hitting all the rows to have a zero.
    // Return -1 on contradiction, otherwise the number still undecided.
    int reduce(State &a, vector<E> *order = nullptr) {
        int priority[36][36]{}; // ordering heuristic only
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
                for (int i = 0; i < 36; i++)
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
                for (int i = 0; i < 36; i++) {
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
        add(0, bit(36) - 1, 0, t, q);
        return !survives(q);
    }
};
// At least one complementary pair passes these necessary conditions.
bool opposite(const Counts &c, const State &a) {
    Mask o = (bit(36) - 1) & ~c.used;
    if (size_of(o) < 4)
        return false;
    for (int i : Members{c.triple}) {
        Mask x = a.U[i] & o;
        if (size_of(x) < 3)
            continue;
        for (int j : Members{a.U[i] & c.triple & ~bit(i)}) {
            Mask y = a.U[j] & o;
            if (size_of(y) < 3)
                continue;
            bool ok = true;
            for (int k = 0; k < 4; k++)
                if (k != i / 9 && k != j / 9 && !(x & y & mask(k)))
                    ok = false;
            if (ok)
                return true;
        }
    }
    return false;
}
bool live(const Rows &f, State &a, bool six) {
    auto h = with_covers(f);
    a = initial(h);
    a.six = six;
    if (!a.close(h) || !independent(h))
        return false;
    return !six || Counts(f).omitted_pair(a);
}
// Test a list considered as complete. A failure raises an exception.
// The return value counts invocations of the last contact search.
int complete(const Rows &f, State a) {
    int k = f.size();
    check(k >= 6);
    Counts c(f);
    if (k == 6) {
        a.six = true;
        if (!opposite(c, a) || !a.close(with_covers(f)) || !c.omitted_pair(a) || !opposite(c, a))
            return 0;
    }
    // Every ray lies on a transversal. If no ray is omitted, its
    // three partners there contribute at least three other labels.
    if (c.used == bit(36) - 1) {
        for (int i = 0; i < 36; i++) {
            int n = 0;
            for (Mask r : f)
                n += !!(r & bit(i));
            if (n + 3 >= k)
                return 0;
        }
    }
    check(Verify().run(f, a));
    return 1;
}
void grow(const Families &start, Mode mode, const char *name) {
    Families F = start;
    for (int k = 3; !F.empty(); k++) {
        Families next;
        int valid = 0, solved = 0;
        for (auto &[key, f] : F) {
            check(f.size() == size_t(k));
            State a;
            if (!live(f, a, mode == Crossing))
                continue;
            valid++;
            if (k >= 6)
                solved += complete(f, a);
            if (mode != Crossing || k < 6)
                Extend(next, f, a, mode).run();
        }
        cout << name << " " << k << "  candidates " << F.size() << "  live " << valid
             << "  searches " << solved << endl;
        F.swap(next);
    }
}
// Repack the rays into consecutive positions within each cover.
struct Packed {
    int multiplicity, defect;
    int width[4]{};
    Mask block[4][3]{};
    Packed(const Rows &f) {
        Counts c(f);
        multiplicity = size_of(c.triple);
        defect = 9 - size_of(c.twice);
        for (int j = 0; j < 4; j++)
            for (int x : Members{c.used & mask(j)}) {
                for (int i = 0; i < 3; i++)
                    if (f[i] & bit(x))
                        block[j][i] |= bit(width[j]);
                width[j]++;
            }
    }
    void add(Rows &f, int j, int k, int offset, int base) const {
        for (int i = 0; i < 3; i++)
            f[base + i] |= block[k][i] << (9 * j + offset);
    }
};
void disjoint(const Families &F) {
    vector<Packed> v;
    for (auto &[key, f] : F) {
        State a;
        if (!live(f, a, false))
            continue;
        Packed p(f);
        if (p.defect < 1)
            continue;
        bool ok = true;
        for (int i = 0; i < 3; i++)
            if (!(f[(i + 1) % 3] & f[(i + 2) % 3] & ~f[i]))
                ok = false;
        if (ok)
            v.push_back(p);
    }
    Families next;
    int64_t total = 0, valid = 0, solved = 0;
    for (size_t h = 0; h < v.size(); h++)
        for (size_t k = 0; k <= h; k++) {
            auto &x = v[h], &y = v[k];
            if (x.multiplicity < y.defect || y.multiplicity < x.defect)
                continue;
            array<int, 4> order{0, 1, 2, 3};
            do {
                bool ok = true;
                for (int j = 0; j < 4; j++)
                    if (x.width[j] + y.width[order[j]] > 9)
                        ok = false;
                if (!ok)
                    continue;
                total++;
                Rows f(6);
                for (int j = 0; j < 4; j++) {
                    x.add(f, j, j, 0, 0);
                    y.add(f, j, order[j], x.width[j], 3);
                }
                State a;
                if (!live(f, a, false))
                    continue;
                valid++;
                solved += complete(f, a);
                Extend(next, f, a, Seventh).run();
            } while (next_permutation(order.begin(), order.end()));
        }
    cout << "Disjoint  " << v.size() << " triples, " << total << " placements, " << valid
         << " live, " << solved << " searches" << endl;
    int n = 0;
    for (auto &[key, f] : next) {
        State a;
        if (!live(f, a, false))
            continue;
        n++;
        complete(f, a);
    }
    cout << "Seventh 7  candidates " << next.size() << "  live " << n << endl;
}
int main() {
    Families F;
    for (Mask choice = 0; choice < 6 * 6 * 6 * 6; choice++) {
        Mask t = choice, z = 0;
        int b = 0;
        for (int j = 0; j < 4; j++) {
            Mask v = t % 6;
            t /= 6;
            z |= (bit(v) - 1) << (j * 9);
            if (v)
                b++;
        }
        if (size_of(z) == 9 && b >= 3) {
            shapes.push_back(z);
            F.emplace(canonical(Rows{z}), Rows{z});
        }
    }

    for (int i = 1; i <= 2; i++) {
        Families next;
        for (auto &[key, f] : F) {
            State a;
            if (live(f, a, false))
                Extend(next, f, a, Start).run();
        }
        F.swap(next);
    }
    cout << "First three rows: " << F.size() << " candidates" << endl;
    grow(F, Four, "Four");
    grow(F, Two, "Two");
    grow(F, One, "One");
    grow(F, Crossing, "Crossing");
    disjoint(F);
    cout << "All dimension-nine cases excluded." << endl;
}
