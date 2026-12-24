"""Test candidate identity Q = L_Z^2 (true in the aligned family and S18): Q = I + 4(X+X^*) on S_A."""
from explore2 import *
for nm in ["10_11_29", "point-C", "point-B"]:
    R = load(nm); a = [k for k in range(3) if len(R.I[k]) == 10][0]
    for Y in range(3):
        for Z in range(3):
            if len({a, Y, Z}) < 3: continue
            try:
                o = analyse(R, a, Y, Z, verbose=False)
            except np.linalg.LinAlgError:
                continue
            X = o['X']; Q = np.eye(10) + 4 * (X + X.conj().T); LZ = o['LZ']; LY = o['LY']
            print(nm, "Y=%d(%d) Z=%d(%d)" % (Y, len(R.I[Y]), Z, len(R.I[Z])),
                  " |Q-LZ^2| %.3e |Q-LZ^*LZ| %.3e |Q-LZ LZ^*| %.3e | |Q-LY^*LY| %.3e  cond MZ %.1e" % (
                np.linalg.norm(Q - LZ @ LZ), np.linalg.norm(Q - LZ.conj().T @ LZ), np.linalg.norm(Q - LZ @ LZ.conj().T),
                np.linalg.norm(Q - LY.conj().T @ LY), np.linalg.cond(o['MZ'])))
