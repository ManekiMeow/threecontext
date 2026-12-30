/*
   Read supports produced by nine_support.cpp. Check all relative labellings.
   Build with g++ -O3 -std=c++17 nine_pairs.cpp -o nine_pairs
*/
#define NINE_LIBRARY
#include "nine_support.cpp"

#include <set>
#include <sstream>
#include <string>

int triple[84], idx[512];
struct Design {
    vector<int> t;
    int n;
    Mask allowed = 0, supported = 0;
    int active[84]{}; // bitset over the <=25 triples in this support
    int disjoint[84]{};
    bool usable[31]{};
    bool eligible = false;
    Design(const vector<int> &V) : t(V), n(V.size()) {
        assert(n >= 20 && n <= 28);
        for (int v : V)
            supported |= point(idx[v]);
        for (int j = 0; j < 84; ++j) {
            int T = triple[j], D = 0;
            for (int i = 0; i < n; ++i)
                if (!(t[i] & T))
                    D |= 1 << i;
            disjoint[j] = D;
            // Each column in (1) is scaled by 2/sqrt(p_y).
            Linear L(n);
            bool possible = true;
            for (int a = 0; a < 9; ++a)
                if (!(T >> a & 1)) {
                    Row r{};
                    for (int i = 0; i < n; ++i)
                        if ((D >> i) & 1)
                            r[i] = (t[i] >> a) & 1;
                    r[n] = 1;
                    if (!L.insert(r)) {
                        possible = false;
                        break;
                    }
                }
            if (!possible)
                continue;
            allowed |= point(j);
            for (size_t h = 0; h < L.pivot.size(); ++h) {
                int i = L.pivot[h];
                auto &r = L.basis[h];
                bool zero = (r[n] == 0);
                for (int k = 0; k < n; ++k)
                    if (k != i && r[k])
                        zero = false;
                if (zero)
                    D &= ~(1 << i);
            }
            active[j] = D;
        }
    }
    void check_usable(int bound) {
        // For each original size x, test a one-sided upper bound against
        // every possible opposing size. There must be >=20 distinct
        // opposing triples. Duplicate assignments on this side are exhaustive.
        array<int, 84> val{};
        for (int j = 0; j < 84; ++j)
            val[j] = population(active[j]);
        for (int x = n; x <= bound; ++x)
            if (population(allowed) >= 20) {
                usable[x] = assign(val, x, 0, 0, x - n, bound);
                if (usable[x])
                    eligible = true;
            }
    }
    bool assign(array<int, 84> &val, int x, int start, int reps, int left, int bound) {
        if (!left) {
            int freq[31]{};
            for (int j = 0; j < 84; ++j)
                if (allowed & point(j))
                    ++freq[val[j]];
            int top = 0, space = 20, largest = 0;
            for (int k = x; k >= 0 && space; k--)
                if (freq[k]) {
                    if (!largest)
                        largest = k;
                    int a = min(space, freq[k]);
                    top += k * a;
                    space -= a;
                }
            for (int y = 20; y <= bound; ++y) {
                int goal = 9 * (x + y - bound - 6) + 6 * (max(x, y) == bound);
                if (top + (y - 20) * largest >= goal)
                    return true;
            }
            return false;
        }
        for (int i = start; i < n; ++i) {
            auto next = val;
            for (int j = 0; j < 84; ++j)
                if ((disjoint[j] >> i) & 1) {
                    next[j] += 1;
                    if (!(reps >> i & 1) && !(active[j] >> i & 1))
                        next[j]++;
                }
            if (assign(next, x, i, reps | (1 << i), left - 1, bound))
                return true;
        }
        return false;
    }
};
using Relabel = array<int, 84>;
vector<Design> all;

void read_data(int bound) {
    // Cache the action on all triples for the empty-full-pattern case.
    vector<array<unsigned char, 84>> transforms;
    Perm rotation;
    iota(rotation.begin(), rotation.end(), 0);
    do {
        int move[512]{};
        for (int i = 1; i < 512; ++i)
            move[i] = move[i & (i - 1)] | 1 << rotation[__builtin_ctz(i)];
        array<unsigned char, 84> perm{};
        for (int i = 0; i < 84; ++i)
            perm[i] = idx[move[triple[i]]];
        transforms.push_back(perm);
    } while (next_permutation(rotation.begin(), rotation.end()));
    string line;
    set<Mask> distinct;
    while (getline(cin, line)) {
        if (line.empty())
            continue;
        istringstream input(line);
        int f, u;
        input >> f;
        vector<int> v;
        while (input >> u)
            v.push_back(u);
        assert(f >= 0 && f <= 4 && v.size() <= size_t(bound));
        Perm p;
        iota(p.begin(), p.end(), 0);
        // Only relabel within the given full pattern; the full labels
        // have already been put in one of six standard positions.
        Mask least = ~Mask(0);
        if (f == 0) {
            for (const auto &perm : transforms) {
                Mask key = 0;
                for (int x : v)
                    key |= point(perm[idx[x]]);
                least = min(least, key);
            }
        } else
            do {
                bool keep = true;
                for (int i = 0; i < f; ++i)
                    if (!binary_search(v.begin(), v.begin() + f, move_points(v[i], p))) {
                        keep = false;
                        break;
                    }
                if (!keep)
                    continue;
                Mask key = 0;
                for (int x : v)
                    key |= point(idx[move_points(x, p)]);
                least = min(least, key);
            } while (next_permutation(p.begin(), p.end()));
        if (!distinct.insert(least).second)
            continue;
        Design D(v);
        D.check_usable(bound);
        if (D.eligible)
            all.push_back(D);
    }
    cerr << "distinct=" << distinct.size() << " retained=" << all.size() << endl;
}
long long tested = 0, bad = 0;
int worst = -1000;
void pairtest(const Design &B, const Design &C, const Relabel &p, const Relabel &q, int bound,
              const Perm &r, int bi, int ci) {
    ++tested;
    int E = 0, h = 0, k = 0;
    int vals[30]{};
    for (int i = 0; i < B.n; i++) {
        int rev = q[idx[B.t[i]]];
        int I = C.active[rev], D = C.disjoint[rev];
        int m = 0;
        for (int w = D; w; w &= w - 1) {
            int j = __builtin_ctz(w);
            bool alpha = B.active[p[idx[C.t[j]]]] >> i & 1;
            bool beta = I >> j & 1;
            E += alpha && beta;
            m += 2 - alpha;
            vals[j] += 2 - beta;
        }
        h = max(h, m);
    }
    for (int j = 0; j < C.n; ++j)
        k = max(k, vals[j]);
    int slack = -1000;
    for (int x = B.n; x <= bound; ++x)
        if (B.usable[x]) {
            for (int y = C.n; y <= bound; ++y)
                if (C.usable[y]) {
                    int lower = 9 * (x + y - bound - 6) + 6 * (max(x, y) == bound);
                    int upper = E + (x - B.n) * h + (y - C.n) * k + (x - B.n) * (y - C.n);
                    slack = max(slack, upper - lower);
                }
        }
    worst = max(worst, slack);
    if (slack < 0)
        return;
    ++bad;
    if (bad <= 20) {
        cerr << "pair " << bi << " " << ci << ": " << E << " " << h << " " << k << " " << slack
             << " p=";
        for (int a : r)
            cerr << a;
        cerr << endl;
    }
}
int main(int argc, char **argv) {
#ifdef NDEBUG
    return 2;
#endif
    assert(argc == 2);
    int target = stoi(argv[1]);
    assert(target == 24 || target == 25);
    int n = 0;
    for (int a = 0; a < 512; ++a)
        if (population(a) == 3) {
            idx[a] = n;
            triple[n++] = a;
        }
    assert(n == 84);
    read_data(target);
    assert(!all.empty());
    Perm r;
    iota(r.begin(), r.end(), 0);
    do {
        int move[512]{};
        for (int j = 1; j < 512; ++j)
            move[j] = move[j & (j - 1)] | 1 << r[__builtin_ctz(j)];
        Relabel p, q;
        for (int j = 0; j < 84; ++j) {
            p[j] = idx[move[triple[j]]];
            q[p[j]] = j;
        }
        for (size_t ci = 0; ci < all.size(); ++ci) {
            const auto &C = all[ci];
            Mask S = 0, F = 0;
            for (int v : C.t)
                S |= point(p[idx[v]]);
            for (Mask W = ~C.allowed & (point(84) - 1); W; W &= W - 1)
                F |= point(p[first(W)]);
            for (size_t bi = 0; bi <= ci; ++bi) {
                const auto &B = all[bi];
                if ((S & ~B.allowed) || (F & B.supported))
                    continue;
                pairtest(B, C, p, q, target, r, bi, ci);
            }
        }
    } while (next_permutation(r.begin(), r.end()));
    cout << "compatible=" << tested << " max_slack=" << worst << " survivors=" << bad << endl;
    if (bad)
        return 1;
}
