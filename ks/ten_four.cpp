// Hitting four further bases in dimension ten. See ten_four.md. C++20.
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
constexpr Mask mask(int j) { return 1023ull << (10 * j); }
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
// At most six zeros in one other cover, at most ten in any two.
bool allowed_zeros(Mask zero, int i) {
    int a[3]{}, r = 0;
    for (int j = 0; j < 4; j++)
        if (j != i)
            a[r++] = size_of(zero & mask(j));
    int u = a[0] + a[1] + a[2] - min({a[0], a[1], a[2]});
    return u <= 10 && max({a[0], a[1], a[2]}) <= 6;
}
Rows with_covers(const Rows &f) {
    Rows a = f;
    for (int i = 0; i < 4; i++)
        a.push_back(mask(i));
    return a;
}
// Every minor on eight rows is bounded by 10^4 < p.
bool independent(const Rows &rows) {
    check(rows.size() <= 8);
    constexpr int64_t p = 1000000007;
    int a[8][40]{}, pivot[8]{}, n = 0;
    for (Mask row : rows) {
        int *v = a[n];
        for (int j : Members{row})
            v[j] = 1;
        for (int i = 0; i < n; i++) {
            int64_t b = v[pivot[i]], c = a[i][pivot[i]];
            if (b)
                for (int j = 0; j < 40; j++)
                    v[j] = (c * v[j] - b * a[i][j]) % p;
        }
        int j = 0;
        while (j < 40 && !v[j])
            ++j;
        if (j == 40)
            return false;
        pivot[n++] = j;
    }
    return true;
}
using Transversal = array<int, 4>;
struct State {
    Mask U[40]{}, L[40]{};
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
        Mask used = 0, doub = 0;
        for (int i = 0; i < 4; i++) {
            doub |= used & H[i];
            used |= H[i];
        }
        Mask o = (bit(40) - 1) ^ used, single = used ^ doub;
        do {
            changed = false;
            // For a double x all possible contacts except itself are
            // singles and doubles from the other two labels, or omissions.
            for (int x : Members{doub}) {
                // Propagate lower and upper cardinality bounds at x.
                auto lim = [&](Mask group, int lo, int hi) {
                    group &= ~bit(x);
                    int p = size_of(group & U[x]), r = size_of(group & L[x]);
                    if (p < lo || r > hi)
                        return false;
                    if (p == lo)
                        for (int y : Members{group & U[x]})
                            fill(x, y);
                    if (r == hi)
                        for (int y : Members{group & U[x] & ~L[x]})
                            zero(x, y);
                    return true;
                };
                // A required contact between neighbours from two covers.
                auto contact = [&](Mask r, Mask s) {
                    int count = 0, y1 = 0, y2 = 0;
                    for (int y : Members{r})
                        if (U[y] & s) {
                            count += size_of(U[y] & s);
                            y1 = y;
                            y2 = first(U[y] & s);
                        }
                    if (!count)
                        return false;
                    if (count == 1) {
                        fill(x, y1);
                        fill(x, y2);
                        fill(y1, y2);
                    }
                    return true;
                };
                if (!lim(used, 10, 40) || !lim(doub, 1, 5))
                    return false;
                Mask out = o & ~mask(x / 10);
                if (!lim(out, 7, size_of(out) - 1))
                    return false;
                bool seven = size_of(U[x] & o) <= 7;
                for (int i = 0; i < 4; i++)
                    if (i != x / 10) {
                        for (int h = 0; h < 4; h++)
                            if (!(H[h] & bit(x)) && !lim(mask(i) & single & H[h], 1, 40))
                                return false;
                        for (int h = 0; h < 4; h++)
                            if (!(H[h] & bit(x)))
                                for (int j = 0; j < 4; j++)
                                    if (j != x / 10 && j != i) {
                                        Mask r = mask(i) & single & H[h] & U[x],
                                             s = mask(j) & single & ~H[h] & U[x];
                                        // Positives avoid the two labels of x.
                                        if (!contact(r, s))
                                            return false;
                                    }
                        if (!lim(mask(i), 5, 40) || !lim(mask(i) & o, 2, 40) ||
                            !lim(mask(i) & single, 2, 40))
                            return false;
                        // If x sees a double in i, x misses at least one omitted
                        // vertex in the other two covers. See ten_four.md.
                        Mask m = doub & mask(i), possible = U[x] & m;
                        Mask other = out & ~mask(i);
                        if (!(other & ~L[x]))
                            for (int y : Members{possible})
                                zero(x, y);
                        if ((L[x] & m) && !lim(other, 4, size_of(other) - 1))
                            return false;
                        if (seven && !(U[x] & m) && !lim(used, 11, 40))
                            return false;
                        if (seven && size_of(U[x] & used & ~bit(x)) <= 10 && !lim(m, 1, 40))
                            return false;
                        if (size_of(U[x] & used & ~bit(x)) <= 10 && !(U[x] & m) && !lim(o, 8, 40))
                            return false;
                        if (seven && !(U[x] & m) && size_of(L[x] & mask(i) & o) >= 3) {
                            if (!lim(used, 11, 11) || !lim(doub, 1, 3) ||
                                !lim(mask(i) & single, 2, 2))
                                return false;
                        }
                        check(other != 0);
                        int u = first(other) / 10;
                        Mask r = other & mask(u) & U[x], s = other & ~mask(u) & U[x];
                        if (!contact(r, s))
                            return false;
                    }
            }
            for (int i = 0; i < 40; i++) {
                if (L[i] & ~U[i] || !allowed_zeros(~U[i], i / 10))
                    return false;
                for (int k = 0; k < 4; k++)
                    if (k != i / 10) {
                        auto r = U[i] & mask(k);
                        check(r != 0);
                        if (!allowed_zeros(~U[i] | bit(first(r)), i / 10))
                            for (int j : Members{r})
                                fill(i, j);
                    }
                for (Mask a : H)
                    if (!(a & bit(i))) {
                        Mask t = U[i] & a;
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
                        if (size_of(t) < 2 || (size_of(t) < 4 && !(t & ~mask(first(t) / 10))))
                            return false;
                    }
            }
            for (int i = 0; i < 40; i++)
                for (int j = i + 1; j < 40; j++)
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
    for (int i = 0; i < 40; i++)
        a.U[i] = (bit(40) - 1), a.L[i] = bit(i);
    for (Mask row : rows)
        for (int x : Members{row})
            a.U[x] &= ~(row ^ bit(x));
    return a;
}
struct Verify {
    Rows f, H;
    Mask hit[40]{};
    vector<Transversal> options;

    using E = pair<int, int>;
    // Require each transversal hitting all the rows to have a zero.
    // Return -1 on contradiction, otherwise the number still undecided.
    int reduce(State &a, vector<E> *order = nullptr) {
        int priority[40][40]{}; // ordering heuristic only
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
                for (int i = 0; i < 40; i++)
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
                for (int i = 0; i < 40; i++) {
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
        add(0, bit(40) - 1, 0, t, q);
        return !survives(q);
    }
};

// A column gives the counts in one cover. Its entries are the number
// omitted, four singleton counts, and six double counts in the order
// below. Reversing this order exchanges complementary pairs.
using Column = array<int, 11>;
int pairs[6] = {3, 5, 6, 9, 10, 12};
int single(Column &c, int i) {
    int z = 0;
    for (int j = 0; j < 4; j++)
        if (pairs[i] & (1 << j))
            z += c[1 + j];
    return z;
}
int row(Column &c, int j) {
    int z = c[j + 1];
    for (int i = 0; i < 6; i++)
        if (pairs[i] & (1 << j))
            z += c[5 + i];
    return z;
}
int active;
Column total;
int tcount = 0;
long long n4 = 0, cand = 0, live = 0;
vector<Column> options;
bool valid(Column &c) {
    for (int j = 0; j < 4; j++)
        if (row(c, j) > 6)
            return false;
    for (int h = 0; h < 6; h++)
        if (total[5 + h]) {
            int p = total[5 + h], q = total[10 - h];
            int l = single(c, 5 - h), z = c[10 - h];
            int ph = c[5 + h];
            // A double of type h in the column must have its required
            // contacts outside it.
            if (ph && (z >= q || l + z > 10 - total[0] + p || c[0] > total[0] - 8 ||
                       single(total, 5 - h) - l < 6))
                return false;
            if (ph < p && (l < 2 || c[0] + l + z < 5))
                return false;
        }
    return true;
}
void make(Column &c, int i, int rest) {
    if (i == 11) {
        if (!rest && valid(c))
            options.push_back(c);
        return;
    }
    for (int j = i == 0 ? 2 : 0; j <= min(rest, total[i]); j++) {
        c[i] = j;
        make(c, i + 1, rest - j);
    }
}

void test4(int i, int j, int k, int l) {
    Rows f(4);
    int pos = 0;
    for (int id : {i, j, k, l}) {
        Column &c = options[id];
        pos += c[0];
        for (int s = 1; s < 11; s++) {
            int cols = s < 5 ? 1 << (s - 1) : pairs[s - 5];
            Mask m = (bit(c[s]) - 1) << pos;
            for (int q = 0; q < 4; q++)
                if ((cols >> q) & 1)
                    f[q] |= m;
            pos += c[s];
        }
    }
    for (Mask r : f) {
        check(size_of(r) == 10);
        int n = 0;
        for (int q = 0; q < 4; q++)
            n += !!(r & mask(q));
        if (n < 3)
            return;
    }

    cand++;
    auto h = with_covers(f);
    State a = initial(h);
    if (!a.close(h) || !independent(h))
        return;
    live++;
    check(Verify().run(f, a));
}
// Form the four ordered columns by matching two pairs with
// complementary totals. Pair lists are built in lexicographic order.
void list4() {
    Column c{};
    options.clear();
    make(c, 0, 10);
    int n = options.size();
    map<Column, vector<pair<int, int>>> group;
    for (int i = 0; i < n; i++)
        for (int j = i; j < n; j++) {
            Column z{};
            bool ok = true;
            for (int p = 0; p < 11; p++) {
                z[p] = options[i][p] + options[j][p];
                if (z[p] > total[p])
                    ok = false;
            }
            if (ok)
                group[z].push_back({i, j});
        }
    for (auto &[x, S] : group) {
        Column y{};
        for (int p = 0; p < 11; p++)
            y[p] = total[p] - x[p];
        auto it = group.find(y);
        if (it == group.end())
            continue;
        auto &T = it->second;
        for (auto [i, j] : S)
            for (auto z = lower_bound(T.begin(), T.end(), pair(j, 0)); z != T.end(); z++) {
                n4++;
                test4(i, j, z->first, z->second);
            }
    }
}
void generate(int k, int m) {
    if (k == 6) {
        if (m < 10)
            return;
        total[0] = m;
        for (int j = 1; j <= 4; j++)
            total[j] = 0;
        for (int j = 0; j < 4; j++) {
            total[j + 1] = 10 - row(total, j);
            if (total[j + 1] < 0)
                return;
        }
        for (int i = 0; i < 6; i++)
            if (total[5 + i] && (single(total, i) < 6 || m - total[5 + i] > 10))
                return;
        array<int, 4> order{0, 1, 2, 3};
        do {
            array<int, 6> r{};
            for (int i = 0; i < 6; i++) {
                int u = 0;
                for (int j = 0; j < 4; j++)
                    if (pairs[i] >> j & 1)
                        u |= 1 << order[j];
                r[i] = total[5 + (find(pairs, pairs + 6, u) - pairs)];
            }
            if (lexicographical_compare(r.begin(), r.end(), total.begin() + 5, total.begin() + 11))
                return;
        } while (next_permutation(order.begin(), order.end()));
        tcount++;
        list4();
        return;
    }
    // Place the inactive complementary pairs first and last.
    if (min(k, 5 - k) < 3 - active) {
        total[5 + k] = 0;
        generate(k + 1, m);
        return;
    }
    for (int a = 1; a <= 8 && m + a <= 18; a++) {
        total[5 + k] = a;
        generate(k + 1, m + a);
    }
}

int main() {
    for (active = 1; active <= 3; active++) {
        tcount = n4 = cand = live = 0;
        generate(0, 0);
        cout << active << " active pairs, " << tcount << " total profiles, " << n4
             << " placements, " << cand << " mixed, " << live << " contact searches" << endl;
    }
    cout << "All four-row obstructions in dimension ten excluded." << endl;
}
