# Test O2 (any d): for w in W, 1 >= ||Pi_X g||^2 + ||Pi_Y g||^2 + ||Pi_Y Pi_X g||^2  (and X<->Y),
# and the mass bound 1 >= c_w (1/m_X + 1/m_Y + 1/(1 - m_X)) (and with m_Y), m_X = sum_{x in N_X(w)} c_x.
from lib import *
worst = {}
for R in all_reals():
    G, adj = info(R)
    res = []
    for k in range(3):
        for l in range(3):
            if l == k: continue
            m = 3 - k - l
            X, Y, W = R.I[k], R.I[l], R.I[m]
            for w in W:
                g = R.V[:, w]
                px = R.Pi[k] @ g; py = R.Pi[l] @ g
                a = np.vdot(px, px).real; b = np.vdot(py, py).real
                yx = R.Pi[l] @ px
                s1 = 1 - a - b - np.vdot(yx, yx).real
                mX = sum(R.c[x] for x in X if adj[w, x]); mY = sum(R.c[y] for y in Y if adj[w, y])
                cw = R.c[w]
                s2 = 1 - cw * (1/mX + 1/mY + 1/(1 - mX))
                res.append((s1, s2))
    res = np.array(res)
    print("%-28s O2 min slack %.4f  (mean %.3f) | mass bound min slack %.4f (mean %.3f)"
          % (R.name, res[:, 0].min(), res[:, 0].mean(), res[:, 1].min(), res[:, 1].mean()))
