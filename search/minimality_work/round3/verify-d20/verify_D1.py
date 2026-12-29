"""D20-1: blowing up a B-C edge adds the new direction e to S_B cap S_C, keeps e perp S_A, keeps all principal-angle
blocks of the three pairs, and adds e as a B-sector of (A,B'), a C-sector of (A,C'), a cap vector of (B',C').
Checked on H33 and on the point-C blow-up (as stand-ins: no d = 19 realization is known)."""
import itertools
import numpy as np
from rlz import h33, blowup, blow, edges_between, check_real
from pair_intersection import pair_blocks


def structure(R, X, Y):
    kap, p, m, cap, secX = pair_blocks(R, X, Y)
    secY = (np.linalg.matrix_rank(R.Pi[Y] - R.P, tol=1e-7) - len(kap) - cap.shape[1])
    return np.sort(kap), cap, secX, secY


for R0 in [h33(), blowup("point-C")]:
    for (k, l) in [(1, 2)]:
        (u, v) = edges_between(R0, k, l)[5]
        R1 = blow(R0, u, v, 0.35 + 0.2j, 0.7, ph=(np.exp(0.3j), 1.0))
        e = np.zeros(R1.D, dtype=complex); e[-1] = 1
        err, tri = check_real(R1)
        print("==", R0.name, "-> blow-up of ctx%d-ctx%d edge:" % (k, l), R1.name, "check err %.1e tri %d, min c %.3e" % (err, tri, R1.c.min()))
        print("   ||Pi_B e - e|| = %.1e, ||Pi_C e - e|| = %.1e, ||Pi_A e|| = %.1e" % (
            np.linalg.norm(R1.Pi[k] @ e - e), np.linalg.norm(R1.Pi[l] @ e - e), np.linalg.norm(R1.Pi[3 - k - l] @ e)))
        for X, Y in itertools.combinations(range(3), 2):
            k0, c0, sx0, sy0 = structure(R0, X, Y); k1, c1, sx1, sy1 = structure(R1, X, Y)
            same = len(k0) == len(k1) and np.allclose(k0, k1, atol=1e-8)
            # where does e sit?  cap / sectors
            Pcap1 = c1 @ c1.conj().T if c1.shape[1] else np.zeros((R1.D, R1.D))
            ecap = np.linalg.norm(Pcap1 @ e)
            print("   pair (%d,%d): blocks %d -> %d (same kappas: %s), cap dim %d -> %d (|P_cap e| = %.3f), sectors (%d,%d) -> (%d,%d)" % (
                X, Y, len(k0), len(k1), same, c0.shape[1], c1.shape[1], ecap, sx0, sy0, sx1, sy1))
