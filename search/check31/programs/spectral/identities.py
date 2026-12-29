"""Every algebraic identity used in S1-S4, evaluated on complex Hermitian data of sizes 10+10+11 with triangle-free support, all degrees
3..5, some edges with value zero (metric indefinite, therefore identities only). Data: ../rows/spectral/formal{1,2,3}.pkl (random)."""
import pickle, itertools, sys
import numpy as np
worst = {}
def eq(name, x, y): worst[name] = max(worst.get(name, 0), float(np.max(np.abs(np.asarray(x)-np.asarray(y)))))
for seed in (1, 2, 3):
    sizes, N, G = pickle.load(open(f"../rows/spectral/formal{seed}.pkl", "rb"))
    n = 31; ctx = np.repeat([0, 1, 2], sizes); idx = [np.flatnonzero(ctx == k) for k in range(3)]; p = np.diag(G).real
    assert np.trace(N@N@N) == 0 and np.abs(G-G.conj().T).max() < 1e-13 and (p > 0).all() and max(abs(p[b].sum()-1) for b in idx) < 1e-12
    assert all(abs(G[i, j]) < 1e-14 for i in range(n) for j in range(n) if i != j and not N[i, j])
    ip = lambda x, y: x.conj()@G@y                          # vectors are coefficient columns on the f_i
    g = np.eye(n)/np.sqrt(p); psi = (ctx == 0).astype(float); I = np.eye(n)
    P = [sum(np.outer(g[:, i], g[:, i].conj()@G) for i in b) for b in idx]; J = np.outer(psi, psi@G)
    for X in P: eq("projections fix the state", G@(X@psi), G@psi)
    A, B, C = P; a, b, c = (X-J for X in P); tr = lambda *M: np.trace(np.linalg.multi_dot(M) if len(M) > 1 else M[0])
    S = 2*(A+B+C)-3*I-3*J; F = a+b+c; Q = sum(tr(X, Y) for X, Y in itertools.permutations(P, 2)).real
    # the formal space has dimension 29 or more; traces are taken over ranges only, so no dimension enters
    eq("S1 Re tr abc = -1", tr(a, b, c).real, -1); eq("S1 tr F = 28", tr(F), 28); s = 2*F-3*I
    eq("S1 tr F s^2 = 4", tr(F, s, s).real, 4); eq("S1 Q = 6+2 sum tr ab", Q, 6+2*(tr(a, b)+tr(b, c)+tr(a, c)).real)
    eq("S1 tr(s^2-9) = 4Q-248", 4*tr(F, F).real-12*tr(F).real, 4*Q-248)
    T0 = (2*(A+B+C)-3*I)@(2*(A+B+C)-3*I)
    eq("S4 T0 = S^2+9J", G@T0, G@(S@S+9*J))
    pm = list(itertools.permutations(P)); D4 = sum(tr(X, Y, X, Y) for X, Y, Z in pm).real; C4 = sum(tr(X, Y, X, Z) for X, Y, Z in pm).real
    X5 = sum(tr(X, Y, Z, Y, Z) for X, Y, Z in pm).real; Fu = A+B+C
    eq("S4 tr F T^2 = 31-243+16Q-16D-32C+80(2X5)", tr(Fu, S, S, S, S).real, 31-243+16*Q-16*D4-32*C4+80*X5)
    eq("S4 sum tr(XTXY) = Q-54+8(2X5)", sum(tr(X, S@S, X, Y) for X, Y, Z in pm).real, Q-54+8*X5)
    # S2, both orders of the two tens
    E = F-1.5*(I-J)
    for (U, V, u, v, iu, iv) in ((A, B, a, b, idx[0], idx[1]), (B, A, b, a, idx[1], idx[0])):
        M = I+2*c; d2 = tr(u, M, v, M).real
        eq("S2 2uEv = u(1+2c)v", G@(2*u@E@v), G@(u@M@v)); eq("S2 d^2 = tr uv-4+4 tr ucvc", d2, tr(u, v).real-4+4*tr(u, c, v, c).real)
        R = 2*c-I; Pi = R@v@R; Xc = I-c
        eq("S2 tr(1-F*F) = 1-d^2", 9-tr(u, R, v, R).real, 1-d2)
        eq("S2 11-Q/2 = d^2+|X(Pa-P)|^2", 11-Q/2, d2+tr(Xc, u-Pi, u-Pi).real); eq("S2 Q/2-9 = d^2+|C(Pa-P)|^2", Q/2-9, d2+tr(c, u-Pi, u-Pi).real)
        K = u@E@v@u+u@v@E@u
        for i in iu:
            Nb = [j for j in iv if N[i, j]]; h = (I[:, Nb].sum(1)); m = p[Nb].sum(); h0 = h-m*psi; g0 = g[:, i]-np.sqrt(p[i])*psi
            eq("S2 <g,(1+2c)h> = sqrt p (1-3m)", ip(g0, M@h0), np.sqrt(p[i])*(1-3*m)); eq("S2 |h0|^2 = m(1-m)", ip(h0, h0), m*(1-m))
            eq("S2 9m = deg-sum of deficits", 9*m, len(Nb)-sum(1-9*p[j] for j in Nb))
            q = ip(U@g[:, i]*0+V@g[:, i], V@g[:, i]).real
            eq("S2 sum |<g_j,g>-3 sqrt pp|^2 = q-6p+9pm", sum(abs(ip(g[:, j], g[:, i])-3*np.sqrt(p[i]*p[j]))**2 for j in Nb), q-6*p[i]+9*p[i]*m)
            for l in iu:
                if l != i and not (N[i, iv]*N[l, iv]).any():
                    eq("S2 K_il = -3/4 sqrt pp+<Eg,Eg>", ip(g[:, i], K@g[:, l]), -.75*np.sqrt(p[i]*p[l])+ip(E@g[:, i], E@g[:, l]))
        # S3 with every singular pair off the state
        T = g[:, iu].conj().T@G@g[:, iv]; uu, vv = np.sqrt(p[iu]), np.sqrt(p[iv]); W, sv, Z = np.linalg.svd(T-np.outer(uu, vv))
        for k in range(9):
            x, y, si = W[:, k], Z[k].conj(), sv[k]; eq("S3 T y = s x, T* x = s y", np.r_[T@y, T.conj().T@x], np.r_[si*x, si*y]); e = 1-si
            By = g[:, iv]@y; Ax = g[:, iu]@x
            eq("S3 |SA-Bb a*|^2 = 2-2s-4Re<Bb,CAa>", sum(ip(r, r).real for r in (S@g[:, i]-np.conj(x[t])*By for t, i in enumerate(iu))), 2-2*si-4*ip(By, C@Ax).real)
            for t, i in enumerate(iu):
                inN = N[i, iv] == 1; d = inN.sum(); eps = 1-9*p[iv]; L = eps[~inN].sum(); Ri = S@g[:, i]-np.conj(x[t])*By
                yN = np.where(inN, y, 0); BN = g[:, iv]@yN; gam = (abs(y[~inN])**2).sum(); al = abs(x[t])**2; Pg = V@g[:, i]; Qi = ip(Pg, Pg).real
                PN = g[:, iv[inN]]@(g[:, iv[inN]].conj().T@G@Ri)
                eq("S3 |S g|^2 = 1-9p", ip(S@g[:, i], S@g[:, i]), 1-9*p[i])
                eq("S3 identity (2)", p[i]*(d-4+L)+(gam-e)*al, ip(PN, PN).real+ip(Ri, 2*np.conj(x[t])*BN-Pg).real)
                w = 2*np.conj(x[t])*BN-Pg; eq("S3 |2aBb_N-P_B g|^2 = Q+4(e-gamma)alpha", ip(w, w).real, Qi+4*(e-gam)*al)
                eq("S3 3 sqrt p v*b_N = (gamma-e)a-R*Bb_N", 3*np.sqrt(p[i])*(vv*yN).sum(), (gam-e)*x[t]-ip(Ri, BN))
                eq("S3 defect 1-6p-Q = |(1-P_N)Sg|^2+p(d-4+L)", 1-6*p[i]-Qi, (1-9*p[i])-sum(abs(ip(g[:, j], S@g[:, i]))**2 for j in iv[inN])+p[i]*(d-4+L))
        sg = np.where(N[np.ix_(iu, iv)] == 1, 1., -1.)
        for t, j in enumerate(iv): eq("S3 (Aw)*(1-2C)B_j = 3 sqrt q", ip(g[:, iu]@(sg[:, t]*uu), g[:, j]-2*C@g[:, j]), 3*np.sqrt(p[j]))
        FF = 4*T.conj().T@T-np.eye(10)-3*np.outer(vv, vv)
        for t, j in enumerate(iv):
            for r, l in enumerate(iv):
                if j != l and not (N[j, iu]*N[l, iu]).any(): eq("S3 F_jl = -3 sqrt qq for disjoint lists", FF[t, r], -3*np.sqrt(p[j]*p[l]))
    # S4 ordered path 8/45, and square roots of same-context pairs
    for X, (Y, Zc) in ((0, (1, 2)), (1, (0, 2)), (2, (0, 1))):
        for i, j in itertools.permutations(idx[X], 2):
            fi, fj = I[:, i], I[:, j]; D0 = p[i]+p[j]; h = ip(P[Y]@fi, P[Zc]@fj).real
            Yi = [P[Y]@fi, P[Zc]@fi]; Yi.append(Yi[0]+Yi[1]-fi); Yj = [P[Zc]@fj, P[Y]@fj]; Yj.append(Yj[0]+Yj[1]-fj)
            val = 0
            for sgn, M in ((1, ((728, 387, 621), (387, 206, 330), (621, 330, 530))), (-1, ((8, 63, 39), (63, 530, 330), (39, 330, 206)))):
                xs = [r+sgn*q for r, q in zip(Yi, Yj)]; xs = [x-ip(psi, x)*psi for x in xs] if sgn > 0 else xs
                val += sum(M[r][q]*ip(xs[r], xs[q]).real for r in range(3) for q in range(3))
            eq("S4 path matrices = 736(D+6h-45D^2/8)", val/736, D0+6*h-45/8*D0**2)
for k, v in worst.items(): print(f"{v:9.1e}  {k}")
print("largest deviation", max(worst.values()), "identities", len(worst))
