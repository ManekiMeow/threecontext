"""Independent value of every row of the area, by source line."""
import sys, time
from t_rows import *
import joint_frame, joint_angles, joint_limits
P1 = (0, 53, 0, -170, -43, 151, 50); R1 = (0, 29, 0, -100, -1, 84, 25)

def reduced(W):
    """operators restricted to the state complement: subtract J from each projection"""
    return [X-W.J for X in W.X]
def tr(M): return float(np.trace(M).real)

def expected(T, src, k, st):
    """st = [(file, line, function, locals), ...]; returns the wanted number or matrix"""
    W, s = T.W, T.s
    f, line, fun, L = st[0]
    up = st[1][3] if len(st) > 1 else {}
    six = [o for os in W.orders.values() for o in os]
    if f == "joint_spectral.py" and fun == "nonedge" or (f == "joint_spectral.py" and line in (142, 150, 152, 156, 158, 167, 168, 169, 177)):
        p, sz = L["p"], L["o"]; dest = p.colours[1]; key = (dest, False, p.counts)
        other = (sz[1], sz[0], sz[2]) if dest else sz
        a1, a2 = dcap(s.views[sz], p.degree()); a3, a4 = dcap(s.views[other], p.degree(1))
        bC = lambda R, j: T.beta(R, j, 2)
        if line == 142:
            fn = [lambda R, o, i, j: (a1-a2*W.t[i])*(a3-a4*W.t[j]), lambda R, o, i, j: (a1-a2*W.t[i])*W.t[j], lambda R, o, i, j: (a3-a4*W.t[j])*W.t[i]][k]
        elif line == 150: fn = lambda R, o, i, j: 1-4*abs(T.beta(R, j, 1+dest))**2
        elif line == 152: fn = lambda R, o, i, j: 1-4*abs(bC(R, j))**2
        elif line == 158: fn = lambda R, o, i, j: W.t[i]*W.t[j]
        elif line == 156:
            def fn(R, o, i, j):
                c = np.array([np.sqrt(W.t[i]*W.t[j]), bC(R, j)]); return np.real(np.outer(c.conj(), c))
        elif line == 167: fn = lambda R, o, i, j: 100*(R.de*(1-9*W.p[j])-abs(T.s_ji(R, i, j))**2)
        elif line == 168:
            fn = lambda R, o, i, j: T.gram([np.sqrt(10*W.t[i])*W.S@W.g[:, j], np.sqrt(10*W.t[j])*W.S@R.g])
        elif line == 169:
            x, y = (1, 2) if k == 0 else (2, 1)
            fn = lambda R, o, i, j: 16-90*(W.p[i]+W.p[j])+540*W.re(W.X[o[x]][:, i], W.X[o[y]][:, j])
        elif line == 177:
            n, m = p.counts[1][2], p.counts[2][2]
            sel = [q for q, c in enumerate((1, n, m, 1)) if c]
            def fn(R, o, i, j):
                c = np.array([np.sqrt(W.t[i]*W.t[j]), T.beta(R, j, 1), T.beta(R, j, 2), T.s_ji(R, i, j)])[sel]
                return 10*np.real(np.outer(c.conj(), c))
        return T.mp(sz, key, fn)
    if f == "joint_spectral.py" and line in (241, 242, 243, 252):
        sz, d = L["o"], L["d"]; H = 41
        if line == 241: return T.mr(sz, d, lambda R, o, i: np.outer(*(2*[np.array([1, R.t, R.q, R.q1])])))
        if line == 242: return T.mr(sz, d, lambda R, o, i: [R.q*R.q1, R.q*(1-R.q-R.q1), R.q1*(1-R.q-R.q1)][k])
        if line == 243: return T.mr(sz, d, lambda R, o, i: T.gram([R.u-R.Au, R.v-R.Av]))
        return T.mr(sz, d, lambda R, o, i: 10*T.gram([R.g, R.u, R.v], H*W.I-20*W.F+(60-H)*W.J))
    if f == "joint_spectral.py" and line == 270:
        return 88-4*sum(tr(W.X[a]@W.X[b]) for a in range(3) for b in range(3) if a != b)
    if f == "joint_spectral.py" and line == 285:
        v = 200*tr(W.F@W.T@W.T)
        for o in six:
            for i in W.blocks[o[0]]:
                R = T.root(o, i); x = R.X[0]@R.Tg; v -= 100*W.re(x, x)
        return v
    if f == "joint_spectral.py" and line in (316, 319, 321):
        sz, d = L["o"], L["d"]; a, b = dcap(s.views[sz], d)
        cols = lambda R: [R.u, R.v, R.h, R.z, R.w, np.sqrt(10*R.t)*W.psi]
        if line == 316: return T.mr(sz, d, lambda R, o, i: (a-b*R.t)*T.gram(cols(R)))
        if line == 319: return T.mr(sz, d, lambda R, o, i: R.t*T.gram(cols(R)))
        first = L["other_y"] is L["yp"]
        def fn(R, o, i):
            z, nb = (R.z, R.nc) if first else (R.w, R.nb)
            rest = W.psi.copy(); rest[nb] = 0
            # psi - R_C psi: write psi in the basis of the same context
            c = np.zeros(W.n, complex); c[[k for k in W.blocks[o[2 if first else 1]] if k not in nb]] = 1
            M = b*T.gram([z, R.t*z, np.sqrt(10*R.t)*c]); M[1, 1] += (a-b*R.t)*R.t*W.re(z, z)
            return M
        return T.mr(sz, d, fn)
    if f == "joint_spectral.py" and line == 362:
        sz, d = L["o"], L["d"]; labels = list(L["groups"])
        def fn(R, o, i):
            A = R.X[0]; pr = lambda x: A@x-R.g*(R.g.conj()@W.G@x)
            cols = [pr(R.u), pr(R.v), pr(R.z), pr(R.w)]+[np.zeros(W.n, complex) for _ in labels]
            for j in W.blocks[o[0]]:
                if j == i: continue
                c = W.counts(o, 0, i, j)
                lab = ((min(c[1][2], 2), min(c[2][2], 2)), not c[1][0], not c[2][0])
                cols[4+labels.index(lab)] = cols[4+labels.index(lab)]+np.sqrt(W.t[i]*W.t[j])*W.g[:, j]
            return T.gram(cols)
        return T.mr(sz, d, fn)
    if f == "joint_spectral.py" and line == 387:
        l2 = st[1][1]; sz, d = up["o"], up["d"]; Ws = L["W"]
        if l2 == 390: op = 10*(W.I-W.J)
        elif l2 == 391: op = 10*(41*W.I-20*W.F+19*W.J)
        elif 392 <= l2 <= 400:
            size = up["size"]; op = 10*((size-9)*(W.I-W.J)-W.T)
        elif l2 == 413: op = sum(d)*W.I-W.T0
        else: raise ValueError(l2)
        return T.mr(sz, d, lambda R, o, i: T.gram([R.word(w) for w in Ws], op)), f"joint_spectral.py:{l2 if not 392 <= l2 <= 400 else 396}"
    if f == "joint_spectral.py" and line in (409, 410, 411):
        sz, d, c = L["order"], L["degree"], L["count"]
        if line == 409: return T.mr(sz, d, lambda R, o, i: c*R.q-W.re(R.u, W.T0@R.u))
        if line == 410: return T.mr(sz, d, lambda R, o, i: (sz[1]-c)*W.re(R.w, R.w)-W.re(R.w, W.T0@R.w))
        return T.mr(sz, d, lambda R, o, i: 10*(sum(1-9*W.p[k] for k in R.nb)*R.q-W.re(R.u, W.T@R.u)))
    if f == "joint_spectral.py" and line == 484:
        l2 = st[1][1]; edge = L["edge"]; sz, d = up["o"], up["d"]
        def fn(R, o, i):
            red = [x-W.psi*(W.psi.conj()@W.G@x) for x in (R.h, R.u, R.v)]
            js_ = R.nb if edge else [j for j in W.blocks[o[1]] if j not in R.nb]
            tot = np.zeros((3, 3))
            for j in js_:
                sg = W.S@W.g[:, j]; c = np.array([sg.conj()@W.G@x for x in red])
                tot += 100*((1-9*W.p[j])*T.gram(red)-np.real(np.outer(c.conj(), c)))
            return tot
        return T.mr(sz, d, fn)
    if f == "joint_spectral.py" and line == 507:
        p, sz = L["p"], L["o"]
        fn = lambda R, o, i, j: 10*T.gram([np.sqrt(W.t[i])*W.S@W.g[:, j], np.sqrt(W.t[j])*W.S@R.g])
        return T.mp(sz, (1, True, p.counts), fn)
    if (f, line) in (("joint_spectral.py", 568), ("joint_frame.py", 12)):
        pol, bound = (P1, 164) if line == 568 else (R1, 148)
        Rd = reduced(W); F = sum(Rd); I0 = W.I-W.J; S = 2*F-3*I0; M = np.zeros_like(F); pw = I0
        for c in pol: M = M+c*pw; pw = pw@S
        return 2*bound-2*tr(F@M)
    if f == "joint_spectral.py" and line == 583:
        o = next(q for q in six if W.sizes[q[0]] == 11); A = W.X[o[0]]; K = A@W.T@A
        return 9*100*tr(K@K)-1000
    if f == "joint_spectral.py" and line in (666, 668, 687, 689):
        kept, x = L["kept"], L["x"]; groups = L["groups"]; tot = 0
        for pi in W.orders[W.sizes]:      # both assignments of the two tens to the slots
            def vec(key):
                side, dg = key; oth = [pi[q] for q in range(3) if q != side]; v = np.zeros(W.n, complex)
                for i in W.blocks[pi[side]]:
                    if (int(W.N[i, W.blocks[oth[0]]].sum()), int(W.N[i, W.blocks[oth[1]]].sum())) == dg:
                        v[i] += 10; v -= 10*W.p[i]*W.psi
                return v
            X = W.X[pi[x]]; y, z = [q for q in range(3) if q != x]
            if line == 666: tot = tot+T.gram([X@vec(q) for q in kept]); continue
            if line == 668: tot = tot+T.gram([vec(q)-X@vec(q) for q in kept if q[0] != x]); continue
            cols = [(q[0], vec(q)) for q in kept]+[(q, W.X[pi[q]]@vec(c)) for q in (y, z) for c in groups[x]]
            M = T.gram([c for _, c in cols]); own = [q for q, _ in cols]
            if line == 687: tot = tot+M
            else: tot = tot+np.array([[(41 if a == b else 0)-20 for b in own] for a in own])*M
        return tot/len(W.orders[W.sizes])
    if f == "joint_angles.py" and line in (34, 47):
        top, den = L["top"], L["den"]
        Rd = reduced(W); tens = [q for q in range(3) if W.sizes[q] == 10]; A, B = Rd[tens[0]], Rd[tens[1]]
        if line == 34:
            m = [9, tr(A@B), tr(A@B@A@B), tr(A@B@A@B@A@B)]; e = [top*a-den*b for a, b in zip(m, m[1:])]
            return [[e[0], e[1]], [e[1], e[2]]]
        sz, d, u, v = L["o"], L["d"], L["u"], L["v"]; basis = L["basis"]
        def fn(R, o, i):
            U, Vv = R.X["abc".index(u)], R.X["abc".index(v)]
            op = 10*(top*U-den*U@Vv@U+(den-top)*W.J)
            return T.gram([R.word(w) for w in basis], op)
        return T.mr(sz, d, fn)
    if (f, line) in (("joint_angles.py", 77), ("joint_limits.py", 28)):
        Rd = reduced(W); tens = [q for q in range(3) if W.sizes[q] == 10]; A, B = Rd[tens[0]], Rd[tens[1]]
        C = Rd[3-sum(tens)]; I0 = W.I-W.J; D = A@(I0+2*C)@B; d2 = tr(B@(I0+2*C)@A@(I0+2*C)@B)
        Q = sum(tr(W.X[a]@W.X[b]) for a in range(3) for b in range(3) if a != b)
        if f == "joint_angles.py":
            return [14-4*tr(A@B@A@B)-2*tr(C@(A+B)), 29*(22-Q)-24*d2, 72*d2-1, 1649-75*Q][k]
        if k == 0:
            a, b = tens; v = 0
            for x, y in ((a, b), (b, a)):
                for i in W.blocks[x]:
                    for j in W.blocks[x]:
                        if i != j:
                            sg = sum((1-2*int(W.N[i, l]))*(1-2*int(W.N[j, l])) for l in W.blocks[y]); v += sg*sg/2
            return v
        return [None, 500*(Q-18)-1000*d2, 1117*(22-Q)-2000*d2-234, 500*(22-Q)-117][k]
    if f == "joint_limits.py" and line in (46, 52, 56, 57, 61):
        p = L["p"]; sz = L["o"]; dest = p.colours[1]; key = (dest, bool(p.edges), p.counts)
        if line == 46: return T.mp(sz, key, lambda R, o, i, j: 9000*(W.t[i]+W.t[j])-2431)
        if line == 52: return T.mp(sz, key, lambda R, o, i, j: 9000*W.t[i]-2431)
        if line == 56: return T.mp(sz, key, lambda R, o, i, j: (9000*W.t[i]-2431)*W.t[j])
        other = (sz[1], sz[0], sz[2]) if dest else sz
        n, m = dcap(s.views[other], p.degree(1))
        if line == 57: return T.mp(sz, key, lambda R, o, i, j: (9000*W.t[i]-2431)*(n-m*W.t[j]))
        side, mask = L["side"], L["mask"]
        return T.mp(sz, key, lambda R, o, i, j: sum(9000*W.t[q]-2431 for q in W.cellset(o, side, mask, i, j)))
    if f == "joint_limits.py" and line == 65:
        sz, d = L["o"], L["d"]; n, m = dcap(s.views[sz], d)
        return T.mr(sz, d, lambda R, o, i: (9000*R.t-2431)*(n-m*R.t))
    return None

def main(seed, mode="full"):
    W = load(seed) if not isinstance(seed, World) else seed; t = time.time()
    s, tab = build(W); V = fill(W, s, tab); T = Tester(W, s, tab, V); assign_spectral(T); assign_incidence(T)
    js.population_projections(s, "full"); joint_frame.apply(s); joint_angles.apply(s); joint_limits.apply(s, sign_gap=False)
    area = ("joint_spectral.py", "joint_frame.py", "joint_angles.py", "joint_limits.py")
    eqs = defaultdict(lambda: [0, 0.]); missing = Counter()
    for row, note in zip(s.eq, s.eq.log):
        if note is None: continue
        k, st = note
        if st[0][0] not in area: continue
        if not V.known(row): missing["eq", st[0][1]] += 1; continue
        size = max([1]+[abs(c*V.v[i]) for i, c in row.items()])
        e = eqs[f"{st[0][0]}:{st[0][1]}"]; e[0] += 1; e[1] = max(e[1], abs(V.ev(row))/size)
    for store in (s.pos, s.blocks):
        for row, note in zip(store, store.log):
            if note is None: continue
            k, st = note
            if st[0][0] not in area: continue
            src = f"{st[0][0]}:{st[0][1]}"
            forms = [x for r in row for x in r] if isinstance(row, list) else [row]
            if not all(V.known(x) for x in forms): missing[src] += 1; continue
            want = expected(T, src, k, st)
            if want is None: missing["no formula "+src] += 1; continue
            if isinstance(want, tuple): want, src = want
            T.compare(src, row, want)
    print("time", f"{time.time()-t:.1f}s", "base", V.checks, len(V.bad))
    print("equations: source, rows, largest relative residual")
    for k, v in sorted(eqs.items()): print("  ", k, v[0], f"{v[1]:.1e}")
    print("inequalities/matrices: source, rows, entries, largest relative difference")
    for k, v in sorted(T.stat.items(), key=lambda z: (z[0].split(":")[0], int(z[0].split(":")[1]))): print("  ", k, v[0], v[1], f"{v[2]:.1e}", "BAD" if k in T.bad else "")
    print("missing", dict(missing))
    for k, v in T.bad.items(): print("BAD", k, len(v), v[:1])
    return T
if __name__ == "__main__": main(sys.argv[1])
