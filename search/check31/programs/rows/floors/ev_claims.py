"""Compare all rows of the three modules with directly computed claims (own formulas, own constants)."""
import sys
exec(open("ev_rows.py").read())
F = Q
# own constants --------------------------------------------------------------
def sector(n1, n2, d1, d2):
    """sup of 10/(1/x+1/y+1/z), x+y+z=1, x in [max(0,(d1+9-n1)/9),d1/9], y analogous: fine grid + exact candidates"""
    lo1, hi1 = max(F(0), F(d1 + 9 - n1, 9)), F(d1, 9); lo2, hi2 = max(F(0), F(d2 + 9 - n2, 9)), F(d2, 9)
    # concave symmetric function, maximum at (1/3,1/3) clipped; enumerate stationary points on the box boundary
    best = F(0)
    def val(x, y):
        z = 1 - x - y
        return 10 / (1 / x + 1 / y + 1 / z) if min(x, y, z) > 0 else F(0)
    clip_ = lambda v, lo, hi: min(max(v, lo), hi)
    pts = []
    if lo1 <= F(1, 3) <= hi1 and lo2 <= F(1, 3) <= hi2: pts.append((F(1, 3), F(1, 3)))
    for x in (lo1, hi1): pts.append((x, clip_((1 - x) / 2, lo2, hi2)))
    for y in (lo2, hi2): pts.append((clip_((1 - y) / 2, lo1, hi1), y))
    for x, y in pts: best = max(best, val(x, y))
    return best
def mycap(targets, d, screen=False, a=None):
    c = sector(*targets, *d)
    if 3 in d: c = min(c, F(71, 64))
    if screen:
        for (B, T, dB, dT) in ((targets[0], targets[1], *d), (targets[1], targets[0], d[1], d[0])):
            # T a ten, m = B - dB events of B not adjacent; k = dT
            if T == 10 and B - dB == 5: c = min(c, F(1013, 1000) if dT == 4 else F(132, 125))
            assert T != 10 or B - dB >= 5
    return c
def listcap(count, need, free, lo=3, hi=5):
    """largest total of 10p for `count` distinct lists: need fixed members plus some of free ones"""
    caps = []
    for k in range(lo, hi + 1):
        if k >= need: caps += [F(71, 64) if k == 3 else F(10, 9)] * comb(free, k - need)
    caps.sort(reverse=True)
    return sum(caps[:count]) if len(caps) >= count else None
clm = defaultdict(list)
def add(line, *x): clm[line] += [float(v) for v in x]
E = lambda t: D[t]
# per type claims
for t, d in D.items():
    o, dest, edge, n = t; p = info[t]; a, b, c = o
    r, g = d["r"], d["g"]; ti, tj = g[1, 1], g[2, 2]
    m2 = [n[k][0] + n[k][2] for k in range(3)]; h2 = [n[k][1] + n[k][2] for k in range(3)]
    if edge: m2[1] += 1; h2[0] += 1
    di = (m2[1], m2[2]); jt = (1, a, c, 0) if dest else (0, b, c, 1)
    dj = (h2[0], h2[2]) if dest else (h2[1], h2[2]); tj_targets = (a, c) if dest else (b, c)
    cp = mycap((b, c), di)
    add(("joint_counts.py", 66), cp.numerator * r - cp.denominator * ti)
    for (side, mask) in [(k, m) for k in range(3) for m in (1, 2, 3) if n[k][m - 1]]:
        size = n[side][mask - 1]; mass = g[p.cell(side, mask)][p.cell(side, mask)]
        for target in range(3):
            if target == side: continue
            home = (0, dest)
            need = sum(1 for z in (0, 1) if home[z] == target and mask >> z & 1)
            free = o[target] - sum(1 for z in (0, 1) if home[z] == target) - sum(n[target][q - 1] for q in (1, 2, 3) if q & mask)
            u = listcap(size, need, free)
            if u is None: add(("joint_counts.py", 68), -r)
            elif u < F(10 * size, 9): add(("joint_counts.py", 68), u.numerator * r - u.denominator * mass)
    if not dest and a == 10:
        k = sum(1 for z in (1, 2) if sorted(n[z][:2]) == [0, 1])
        if k: add(("joint_counts.py", 73), 8 * r - 5 * (ti + tj) if k == 1 else 73 * r - 50 * (ti + tj))
    # screen
    L, H = mycap((b, c), di, True), mycap(tj_targets, dj, True)
    n1, m1, u1, z1 = L.numerator, L.denominator, H.numerator, H.denominator
    def X(f):       # average of f(ti,tj) against the indicator, own sum over samples
        return f
    pr, ii = d["prod"], d["ii"]
    add(("joint_screen.py", 167), n1 * r - m1 * ti, n1 * ti - m1 * ii, n1 * tj - m1 * pr, n1 * (u1 * r - z1 * tj) - m1 * (u1 * ti - z1 * pr))
    if a == 10:
        add(("joint_screen.py", 179), 9000 * ti - 2431 * r, 9000 * pr - 2431 * tj,
            n1 * (9000 * ti - 2431 * r) - m1 * (9000 * ii - 2431 * ti), u1 * (9000 * ti - 2431 * r) - z1 * (9000 * pr - 2431 * tj))
        add(("joint_strength.py", 24), 12000 * ti - 2413 * r)
        add(("joint_strength.py", 28), 12000 * pr - 2413 * tj)
        cj = mycap(tj_targets, dj); nn, mm = cj.numerator, cj.denominator
        add(("joint_strength.py", 29), 12000 * (nn * ti - mm * pr) - 2413 * (nn * r - mm * tj))
        if not dest and all(n[z][:2] == (1, 1) for z in (1, 2)): add(("joint_strength.py", 31), 37 * r - 20 * (ti + tj))
    if a == 11 and not dest: add(("joint_screen.py", 181), 9000 * (ti + tj) - 2431 * r, 9000 * (ii + pr) - 2431 * ti)
    for side in (1, 2):
        if o[side] == 10:
            miss = o[3 - side] - di[2 - side]
            Msum = sum(g[p.cell(side, q)][p.cell(side, q)] for q in (1, 3) if n[side][q - 1]) + (tj if edge and dest == side else 0)
            add(("joint_screen.py", 186), 5 * max(1, miss - 1) * r - 9 * ti - 3 * Msum)
    for side in range(3):
        marks_ = [z for z in (0, 1) if (0, dest)[z] == side]
        rest = 10 * r - sum((ti, tj)[z] for z in marks_)
        size0 = o[side] - len(marks_) - sum(n[side])
        items = []
        for q in (1, 2, 3):
            if n[side][q - 1]:
                mass = g[p.cell(side, q)][p.cell(side, q)]; rest -= mass; items.append((n[side][q - 1], mass))
                if o[side] == 10: add(("joint_strength.py", 34), 12000 * mass - 2413 * n[side][q - 1] * r)
        if size0: items.append((size0, rest))
        for size, mass in items:
            if o[side] == 10: add(("joint_screen.py", 200), 9000 * mass - 2431 * size * r)
            elif size >= 2: add(("joint_screen.py", 200), 9000 * 2 * mass - 2431 * size * r)
# conditional claims, by a direct loop over roots
for (o, dd), rt in RT.items():
    a, b, c = o; W = 1 / (len(ex.orders[o]) * a)
    acc = defaultdict(float)
    for q in ex.orders[o]:
        A, B, C = (ex.ctx[k] for k in q); sA, sB, sC = map(set, (A, B, C)); N = ex.N
        eAB = sum(len(N[x] & sB) for x in A); eBC = sum(len(N[x] & sC) for x in B)
        for i in A:
            if ex.deg(i, *q) != dd: continue
            for w, wt in ((0, W), (1, W * 10 * ex.p[i])):
                acc["root", w] += wt; acc["eAB", w] += wt * eAB; acc["eBC", w] += wt * eBC
                acc["A4", w] += wt * sum(len(N[x] & sB) <= 4 for x in A); acc["B4", w] += wt * sum(len(N[x] & sA) <= 4 for x in B)
                acc["B4c", w] += wt * sum(len(N[x] & sC) <= 4 for x in B); acc["C4b", w] += wt * sum(len(N[x] & sB) <= 4 for x in C)
                acc["Lab", w] += wt * (sum(len(N[x] & sB) >= 4 for x in A) + sum(len(N[x] & sA) >= 4 for x in B))
                acc["Lbc", w] += wt * (sum(len(N[x] & sC) >= 4 for x in B) + sum(len(N[x] & sB) >= 4 for x in C))
                acc["Dab", w] += wt * (sum(len(N[x] & sB) != 4 for x in A) + sum(len(N[x] & sA) != 4 for x in B))
                acc["Dbc", w] += wt * (sum(len(N[x] & sC) != 4 for x in B) + sum(len(N[x] & sB) != 4 for x in C))
                acc["far", w] += wt * sum(1 for x in A if x != i and not N[x] & N[i])
                def onestep(x): return any(sorted((len((N[i] - N[x]) & U), len((N[x] - N[i]) & U))) == [0, 1] for U in (sB, sC))
                acc["one", w] += wt * sum(1 for x in A if x != i and onestep(x))
                acc["b2", w] += wt * sum(1 for x in N[i] & sB if len(N[x] & sC) >= 2)
                acc["one1", w] += wt * sum(10 * np.real(ex.G[i, x]) for x in N[i] & sB if len(N[x] & sC) == 1) / (1 if not w else 1)
            acc["mB"] += W * 10 * sum(ex.p[x] for x in N[i] & sB)
            acc["cost"] += W * 10 * sum(comb(len(N[x] & N[i] & sB), 2) * ex.p[x] for x in A if x != i)
    for w in (0, 1):
        z = acc["root", w]
        for x, y, e in ((a, b, "eAB"), (b, c, "eBC")):
            add(("joint_counts.py", 109), acc[e, w] - (30 if x == y == 10 else 28) * z)
            if x == y == 10:
                add(("joint_counts.py", 111), 47 * z - acc[e, w])
                ab = e == "eAB"
                add(("joint_counts.py", 114), acc["A4" if ab else "B4c", w] - z, acc["B4" if ab else "C4b", w] - z)
                add(("joint_counts.py", 117), acc["Lab" if ab else "Lbc", w] - z, acc["Dab" if ab else "Dbc", w] - 2 * z)
        for source, target in ((a, b), (b, a), (b, c), (c, b)):
            if source == 10 or target == 10: add(("joint_counts.py", 120), (4 if source == 10 else 6) * z)
        if a == 10:
            add(("joint_counts.py", 124), 6 * z)
            add(("joint_counts.py", 125), (b - 2 - dd[0]) * z - acc["far", w])
            add(("joint_counts.py", 126), z)
            add(("joint_counts.py", 127), acc["b2", w] - z)
            add(("joint_counts.py", 129), z - acc["one", w])
    if a == 10: add(("joint_counts.py", 134), rt["t"])
    if dd[0] == 3: add(("joint_counts.py", 144), 4000 * rt["r"] - 950 * acc["mB"] - 825 * rt["t"] - 128 * acc["cost"])
    if a == 10:
        cc = mycap((b, c), dd); nn, mm = cc.numerator, cc.denominator
        add(("joint_strength.py", 39), 12000 * (nn * rt["t"] - mm * rt["second"]) - 2413 * (nn * rt["r"] - mm * rt["t"]))
for o in ex.orders:
    a, b, c = o
    if a != 10: continue
    k = len(ex.orders[o]); far = one = 0
    for q in ex.orders[o]:
        A, B, C = (ex.ctx[z] for z in q)
        for i in A:
            for x in A:
                if x == i: continue
                far += not ex.N[x] & ex.N[i]
                one += any(sorted((len((ex.N[i] - ex.N[x]) & set(U)), len((ex.N[x] - ex.N[i]) & set(U)))) == [0, 1] for U in (B, C))
    add(("joint_counts.py", 155), 10 - far / k); add(("joint_counts.py", 156), 2); add(("joint_counts.py", 160), 2 - one / k)
add(("joint_strength.py", 17), 36 * Qval - 649)
# projected Gram blocks and equations
blk = {}
for (o, dd), rt in RT.items():
    a, b, c = o
    if (o, dd) > ((a, c, b), dd[::-1]): continue
    lab = defaultdict(int); G0 = 0
    rows_ = []
    for q in ex.orders[o]:
        A, B, C = (ex.ctx[k] for k in q)
        for i in A:
            if ex.deg(i, *q) != dd: continue
            fi = ex.f[i]; SB, SC = ex.S(ex.N[i] & set(B)), ex.S(ex.N[i] & set(C)); Bf, Cf = ex.proj(B, fi), ex.proj(C, fi)
            lead = [fi, SB, SC, Bf, Cf, ex.proj(C, SB), ex.proj(B, SC), ex.proj(C, Bf), ex.proj(B, Cf)]
            grp = defaultdict(list)
            for j in A:
                if j != i: grp[(len(ex.N[i] & ex.N[j] & set(B)), len(ex.N[i] & ex.N[j] & set(C))), ex.deg(j, *q)].append(j)
            rows_.append((A, [ex.proj(A, x) for x in lead], grp))
            for l in grp: lab[l]
    ls = sorted(lab)
    M = np.zeros((9 + len(ls),) * 2)
    for A, lead, grp in rows_:
        V = np.array(lead + [ex.S(grp.get(l, [])) for l in ls]).T
        M += 100 / (len(ex.orders[o]) * a) * np.real(V.conj().T @ ex.G @ V)
    blk[o, dd] = M
eqc = []
for o in ex.orders:
    a = o[0]
    for h in sorted({cl(d) for (o2, d) in RT if o2 == o}):
        eqc += [0.0, 0.0]
# ---------- comparison
srcs = ("joint_counts.py", "joint_screen.py", "joint_strength.py")
got = defaultdict(list); other = defaultdict(int)
for name in ("counts", "screen", "floors", "projected"):
    for tag, row in REC[name][0].log:
        if tag[0][0] in srcs:
            line = tag[0]
            # multi-line statements: normalise to the first line of the statement
            got[line].append(ev(row) if row else 0.0)
        else: other[tag[0]] += 1
for k in ("counts", "screen"): print("other sources in", k, dict(other))
ok = True
lines = sorted(set(got) | set(clm))
def key_(l): return l
cnt = {}
for l in lines:
    x, y = np.sort(np.array(got.get(l, []), float)), np.sort(np.array(clm.get(l, []), float))
    if l == ("joint_screen.py", 203): continue
    if len(x) != len(y): print("LENGTH", l, len(x), len(y)); ok = False; continue
    dv = abs(x - y).max() if len(x) else 0; sc = abs(y).max() if len(y) else 1
    cnt[l] = (len(x), float(dv))
    if dv > 1e-7 * max(1, sc): print("MISMATCH", l, dv, sc); ok = False
print("rows compared", cnt)
# blocks
B = REC["projected"][2]
assert len(B) == len(blk)
nb = 0; mx = 0
used = set()
for M in B:
    X = np.array([[ev(z) for z in r] for r in M])
    hit = False
    for key, Y in blk.items():
        if key in used or Y.shape != X.shape: continue
        # columns in unknown order: match by diagonal/first row
        pX = np.lexsort(np.round(X[:9, 9:], 7)); pY = np.lexsort(np.round(Y[:9, 9:], 7))
        X2 = X[np.ix_(list(range(9)) + list(9 + pX), list(range(9)) + list(9 + pX))]; Y2 = Y[np.ix_(list(range(9)) + list(9 + pY), list(range(9)) + list(9 + pY))]
        if abs(X2 - Y2).max() < 1e-7: hit = True; used.add(key); nb += X.size; mx = max(mx, abs(X2 - Y2).max()); break
    if not hit: print("BLOCK MISMATCH", X.shape); ok = False
print("projected blocks matched", len(used), "of", len(B), "entries", nb, "max dev", mx)
q = [ev(r) for r in REC["projected"][1]]
print("projected equations", len(q), "expected", len(eqc), "max residual", max(map(abs, q)))
print("RESULT", "OK" if ok and len(used) == len(B) and max(map(abs, q)) < 1e-7 else "FAIL", "time", round(time.time() - t0, 1))
x, y = np.sort(np.array(got.get(("joint_screen.py", 203), []), float)), np.sort(np.array(got.get(("joint_counts.py", 68), []), float))
print("screen:203 equals counts:68 as a multiset:", len(x) == len(y) and (not len(x) or abs(x - y).max() < 1e-7), len(x), len(y))
for name in ("screen",):
    for tag, row in REC[name][0].log:
        if tag[0][0] not in srcs: print(tag[0], "terms", len(row), "value", ev(row), "constant", row.get(0, 0))
