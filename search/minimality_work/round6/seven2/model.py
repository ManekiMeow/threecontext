"""Coordinate model of the seven-plane rank-one case of (10,10,10) in d = 19 (real by SEV-R19) or with a free Gram
determinant (d = 20).  Coordinates: S_A = (psi; e_1..e_7; m; l), S_B = (psi; e_1..e_7; y_N; b'), S_C = (psi; e_1..e_7; z_N; c'),
signs chosen so that beta_B = <b'|l> > 0, beta_C = <c'|l> > 0, <b'|c'> = -sqrt(nu), beta_B beta_C sqrt(nu) = 3a/8, a = alpha^2.
Guidance only: event-level residuals are minimised numerically, nothing here is a proof."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
def shape(a, nu, swap=False, bB=None):
    p = 0.375*a/np.sqrt(nu)
    if bB is None:
        S = (1-nu)*(1-a) - 0.75*a
        if S < 2*p: return None
        x = (np.sqrt(S+2*p) + np.sqrt(S-2*p))/2; y = (np.sqrt(S+2*p) - np.sqrt(S-2*p))/2
        bB, bC = (y, x) if swap else (x, y)
    else: bC = p/bB
    al = np.sqrt(a); h = np.sqrt(3)/2*al
    MAB = np.zeros((10,10)); MAC = np.zeros((10,10)); MBC = np.zeros((10,10))
    MAB[0,0] = MAC[0,0] = MBC[0,0] = 1
    for k in range(1,9): MAB[k,k] = MAC[k,k] = .5; MBC[k,k] = -.5
    MAB[9,8] = h; MAB[9,9] = bB; MAC[9,8] = -h; MAC[9,9] = bC; MBC[9,9] = -np.sqrt(nu)
    return dict(MAB=MAB, MAC=MAC, MBC=MBC, a=a, nu=nu, bB=bB, bC=bC, h=h)
def rand_orth(rng, n=10):
    Q, R = np.linalg.qr(rng.normal(size=(n,n))); Q = Q*np.sign(np.diag(R))
    Q = Q*np.where(Q[0] < 0, -1, 1); return Q
def subspace_check(s):
    """assemble the projectors from the Gram matrix of the three canonical bases and test the model"""
    G = np.eye(30); G[:10,10:20] = s['MAB']; G[10:20,:10] = s['MAB'].T; G[:10,20:] = s['MAC']; G[20:,:10] = s['MAC'].T
    G[10:20,20:] = s['MBC']; G[20:,10:20] = s['MBC'].T
    w = np.linalg.eigvalsh(G); tr = np.trace(s['MAB']@s['MBC']@s['MAC'].T)
    return w, tr
if __name__ == "__main__":
    for a, nu in [(.1,.3),(.2,.25),(.05,.7),(.15,.1)]:
        s = shape(a, nu)
        if s is None: print(a, nu, None); continue
        w, tr = subspace_check(s)
        print(a, nu, "beta", s['bB'], s['bC'], "min eig", w.min(), "rank", (w > 1e-9).sum(), "tr ABC", tr)
