"""joint_residual.py: direct test of the expansion of R_Z(x) = sum_{b in Z} Gram(Q_b f_b, Q_b Phi), of the four partner columns v_y, of the
counts h_y and of the double count of E_A, for all six orders of the contexts, on the formal data (sizes 10,10,11, degrees 3..5)."""
import pickle, itertools
import numpy as np
worst = {}
def eq(n, x, y): worst[n] = max(worst.get(n, 0), float(np.max(np.abs(np.asarray(x)-np.asarray(y)))))
for seed in (1, 2, 3):
    size, N, G = pickle.load(open(f"../rows/spectral/formal{seed}.pkl", "rb"))
    ctx = np.repeat([0, 1, 2], size); idx = [np.flatnonzero(ctx == k) for k in range(3)]; p = np.diag(G).real; I = np.eye(31); g = I/np.sqrt(p); psi = (ctx == 0)*1.
    g2 = lambda y, v: g[:, y].conj()@G@v                    # <g_y, v>
    for A, B, C in itertools.permutations(idx):
        EA = {True: 0., False: 0.}; cnt = {True: 0., False: 0.}
        for b in B:
            e = sum(abs(g2(y, I[:, b]))**2 for y in A); n = N[b, A].sum(); cnt[True] += n*e; cnt[False] += (len(A)-n)*e
        for x in A:
            S = [b for b in B if N[x, b]]; Tn = [c for c in C if N[x, c]]; FS, FT = I[:, S].sum(1), I[:, Tn].sum(1); Phi = np.column_stack([psi, FS, FT, I[:, x]])
            for inside in (True, False):
                Z = S if inside else [b for b in B if not N[x, b]]; FZ = I[:, Z].sum(1); R = np.zeros((5, 5), complex)
                for b in Z:
                    nb = [y for y in list(A)+list(C) if N[y, b]]
                    Qb = I-sum(np.outer(g[:, y], g[:, y].conj()@G) for y in nb); V = Qb@np.column_stack([I[:, b], Phi]); R += V.conj().T@G@V
                if inside: eq("last column zero for Z=N_B(x)", R[4], 0)
                W = np.zeros((5, 5)); eA = sum(abs(g2(y, I[:, b]))**2 for y in A for b in Z); eC = sum(abs(g2(y, I[:, b]))**2 for y in C for b in Z); EA[inside] += eA
                W[0, 0] = (FZ.conj()@G@FZ).real-eA-eC; W[0, 1:] = (FZ.conj()@G@Phi).real; W[1:, 1:] = len(Z)*(Phi.conj().T@G@Phi).real
                for y in list(A)+list(C):
                    common = int((N[x, B]*N[y, B]).sum()); h = common if inside else int(N[y, B].sum())-common
                    assert h == sum(N[y, b] for b in Z)
                    v = np.array([g2(y, Phi[:, k]) for k in range(4)]); s = np.sqrt(p[y])
                    if y == x: eq("column y=x", v, s)
                    elif y in A: eq("columns y in A", v[[0, 3]], [s, 0])
                    elif N[x, y]: eq("columns y in N_C(x)", v[[0, 1, 2]], [s, 0, s])
                    else: eq("columns y in C, not N_C(x)", v[[0, 2, 3]], [s, 0, 0])
                    u = v[1] if inside else v[0]-v[1]; eq("u_y", u, g2(y, FZ))
                    if not h: eq("h=0 gives u=0 and no term", u, 0); continue
                    W[0, 1:] -= (np.conj(u)*v).real; W[1:, 1:] -= h*np.outer(v.conj(), v).real
                eq("R_Z(x) expansion", np.triu(R.real), np.triu(W))
        for t in (True, False): eq("double count of E_A", EA[t], cnt[t])
for k, v in worst.items(): print(f"{v:8.1e}  {k}")
