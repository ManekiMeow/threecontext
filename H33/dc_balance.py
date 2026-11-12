"""Choose the free signs of an H33 realization so that the pulse trains carry as little DC as possible.

The modulators are AC-coupled (50 kHz), so every frame's sum of drive amplitudes must be compensated
(fpga-design.md, section 2b). Two sign choices change no probability and no ray, so they are free:

  * coordinate signs D = diag(+-1) on all 20 coordinates: psi -> D psi and every basis vector b -> D b. Context A
    stays the identity basis (e_i -> +-e_i is the same ray). On the nine points D gives psi = (+-1,...,+-1,0,...,0)/3;
    we take five + and four - (or the reverse), so psi's sum drops from 9 FS to 1 FS (FS = largest |amplitude|).
    Among those, and over all signs of coordinates 10..20, D minimizes the worst |sum| / FS of the 60 basis vectors
    that OUT1 prepares for orthogonality checks.
  * row signs of B and C (b_j -> -b_j): chosen so that OUT2's outputs y = U psi sum to exactly zero for psi
    (six events +1/sqrt12, six -1/sqrt12), and, among those, so that the worst |sum_j y_j| / FS over all 60 test
    preparations is smallest. A's rows are not flipped: A stays exactly the identity.

All searches are exhaustive. The L-infinity norm of the bases is unchanged.

Usage: python3 H33/dc_balance.py [--in H33/H33_alt.npz] [--out H33/H33_alt_balanced.npz]
"""
import argparse, itertools, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h33


def coordinate_signs(P):
    mx = np.abs(P).max(1)
    last = np.array(list(itertools.product([1, -1], repeat=11)))
    best = (np.inf, None)
    for f in itertools.product([1, -1], repeat=9):
        if abs(sum(f)) != 1:
            continue
        tot = (P[:, :9] @ np.array(f))[None, :] + last @ P[:, 9:].T
        obj = (np.abs(tot) / mx).max(1)
        i = obj.argmin()
        if obj[i] < best[0] - 1e-12:
            best = (obj[i], np.r_[f, last[i]])
    return best[1], best[0]


def row_signs(Y, y):
    """Signs s (20,) with s.y = 0, minimizing max_p |sum_j s_j Y[p, j]| / max_j |Y[p, j]|."""
    S = np.array(list(itertools.product([1, -1], repeat=20)), dtype=np.int8)
    S = S[np.abs(S @ y) < 1e-12].astype(float)
    obj = (np.abs(S @ Y.T) / np.abs(Y).max(1)).max(1)
    i = obj.argmin()
    return S[i], obj[i]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--in", dest="inp", default=os.path.join(h33.HERE, "H33_alt.npz"))
    ap.add_argument("--out", default=os.path.join(h33.HERE, "H33_alt_balanced.npz"))
    a = ap.parse_args()
    state, bases = h33.load(a.inp)
    P = bases.reshape(-1, h33.D)                                     # the 60 vectors OUT1 can prepare
    fs = lambda v: np.abs(v.sum(-1)) / np.abs(v).max(-1)
    D, prep_worst = coordinate_signs(P)
    state2, bases2 = state * D, bases * D
    bases2[0] = np.eye(h33.D)                       # D e_i = +-e_i is the same ray: A stays exactly the identity
    print(f"coordinate signs D = {D.astype(int).tolist()}")
    print(f"  psi on OUT1: |sum|/FS {fs(state):.0f} -> {fs(state2):.0f};  "
          f"worst basis-vector prep: {fs(P).max():.3f} -> {prep_worst:.3f}")
    signs = np.ones((3, h33.D))
    for k, X in ((1, "B"), (2, "C")):
        Y = bases2.reshape(-1, h33.D) @ bases2[k].T                   # outputs of context k for all 60 preps
        y = bases2[k] @ state2
        s, worst = row_signs(Y, y)
        signs[k] = s; bases2[k] = s[:, None] * bases2[k]
        print(f"  OUT2 context {X}: psi |sum y|/FS {fs(bases[k] @ state):.0f} -> {fs(bases2[k] @ state2):.0f};  "
              f"worst over test preps: {fs(bases.reshape(-1, h33.D) @ bases[k].T).max():.3f} -> {worst:.3f}")
    print(f"  OUT2 context A: psi |sum y|/FS = {fs(bases2[0] @ state2):.0f} (A stays the identity)")
    worst = h33.verify(state2, bases2, signed_state=True)
    tot, ev = h33.linf(bases2)
    h33.save(a.out, state2, bases2, coordinate_signs=D, row_signs=signs, linf=tot, linf_events=ev)
    print(f"wrote {os.path.relpath(a.out)}: verified to {worst:.1e}; L-infinity {tot:.12f} (unchanged)")


if __name__ == "__main__":
    main()
