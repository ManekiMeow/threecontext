"""Guidance: Levenberg-Marquardt on residuals G_xy * <g_x|Pi_W|g_y> for chosen pairs, shape (a,nu,swap) fixed or free."""
import os, sys, time
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
from model import shape, rand_orth
I, J = np.triu_indices(10, 1)
def skew_basis_action_left(G):   # d(X^T G) for X = E_ij - E_ji : (X^T G) = -(X G); returns (45,10,10)
    D = np.zeros((45,10,10)); r = np.arange(45)
    D[r, I, :] -= G[J, :]; D[r, J, :] += G[I, :]; return D
def skew_basis_action_right(G):  # G X
    D = np.zeros((45,10,10)); r = np.arange(45)
    D[r, :, J] += G[:, I].T; D[r, :, I] -= G[:, J].T; return D
def mats(s, UA, UB, UC):
    return UA.T@s['MAB']@UB, UA.T@s['MAC']@UC, UB.T@s['MBC']@UC
def expm_skew(v):
    X = np.zeros((10,10)); X[I,J] = v; X[J,I] = -v
    A = np.eye(10) - X/2; return np.linalg.solve(A, np.eye(10) + X/2)
def run(s, rng, pairs, it=150):
    U = [rand_orth(rng) for _ in range(3)]
    MB = {'AB': s['MAB'], 'AC': s['MAC'], 'BC': s['MBC'], 'BA': s['MAB'].T, 'CA': s['MAC'].T, 'CB': s['MBC'].T}
    KM = {'BC': MB['BA']@MB['AC'], 'AB': MB['AC']@MB['CB'], 'AC': MB['AB']@MB['BC']}
    ix = dict(A=0, B=1, C=2); mu = 1e-2
    def res(U):
        out = []
        for p in pairs:
            x, y = ix[p[0]], ix[p[1]]
            out.append(((U[x].T@MB[p]@U[y])*(U[x].T@KM[p]@U[y])).ravel())
        return np.concatenate(out)
    r = res(U); f = r@r
    for _ in range(it):
        Jm = []
        for p in pairs:
            x, y = ix[p[0]], ix[p[1]]
            G = U[x].T@MB[p]@U[y]; K = U[x].T@KM[p]@U[y]
            JJ = np.zeros((135,100))
            JJ[45*x:45*x+45] += (skew_basis_action_left(G)*K + G*skew_basis_action_left(K)).reshape(45,100)
            JJ[45*y:45*y+45] += (skew_basis_action_right(G)*K + G*skew_basis_action_right(K)).reshape(45,100)
            Jm.append(JJ)
        Jm = np.concatenate(Jm, axis=1); g = Jm@r; H = Jm@Jm.T
        ok = False
        for _t in range(8):
            st = -np.linalg.solve(H + mu*np.eye(135), g)
            V = [U[k]@expm_skew(st[45*k:45*k+45]) for k in range(3)]
            rn = res(V); fn = rn@rn
            if fn < f: ok = True; break
            mu *= 4
        if not ok: break
        dec = f - fn; U, r, f = V, rn, fn; mu = max(mu/5, 1e-12)
        if f < 1e-24 or dec < 1e-9*f: break
    return f, U
if __name__ == "__main__":
    pairs = sys.argv[1].split(','); T = float(sys.argv[2]); seed = int(sys.argv[3]); rng = np.random.default_rng(seed)
    t0 = time.time(); best = []; n = 0
    while time.time() - t0 < T:
        a = rng.uniform(.02, .33); nu = rng.uniform(.03, .95); s = shape(a, nu, swap=rng.random() < .5)
        if s is None: continue
        f, U = run(s, rng, pairs); n += 1
        best.append((f, a, nu, s['bB'], s['bC'], [np.sort(np.abs(u[0]))[:3].round(3).tolist() for u in U]))
    best.sort(key=lambda t: t[0])
    print(pairs, "starts", n)
    for b in best[:8]: print("%.3e a=%.3f nu=%.3f bB=%.3f bC=%.3f" % b[:5], b[5])
    print("quantiles", np.quantile([b[0] for b in best], [0, .1, .25, .5, .75]))
