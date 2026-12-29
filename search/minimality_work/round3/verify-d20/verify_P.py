"""Referee checks of D20-6 (Lemma P, exact pairs) and D20-7 (Corollary P2) on all test realizations.
Independent code (does not reuse the round-2 scripts)."""
import itertools
import numpy as np
from rlz import base_realizations, extra_realizations, split_realizations, check_real

TOL = 1e-9


def kdim(R, X, Y):
    w = np.linalg.eigvalsh(R.Pi[X] @ R.Pi[Y] @ R.Pi[X]); return int((w > 1 - 1e-8).sum())


def analyse(R):
    G = R.V.conj().T @ R.V; adj = np.abs(G) > TOL; np.fill_diagonal(adj, False)
    s = np.sqrt(R.c); pos = R.c > 1e-12; rig = np.abs(R.c - 1 / 9) < 1e-9
    sizes = [len(I) for I in R.I]; psizes = [int(pos[I].sum()) for I in R.I]
    out = []
    # robust edge formula on all cross edges: G_xz = 3 s_x s_z + 2 <x|E|z>
    EG = R.V.conj().T @ R.E @ R.V
    m = adj & (R.ctx[:, None] != R.ctx[None, :])
    err_edge_all = np.abs(G - 3 * np.outer(s, s) - 2 * EG)[m].max()
    out.append("  robust edge formula G = 3ss + 2<E> on all edges: max err %.1e" % err_edge_all)
    for X, Z in itertools.permutations(range(3), 2):
        Y = 3 - X - Z
        IX, IZ = R.I[X], R.I[Z]
        nrm = np.linalg.norm(R.Pi[Z] @ R.E @ R.Pi[X], 2)
        Xp = [x for x in IX if pos[x]]; Zp = [z for z in IZ if pos[z]]
        fZ = np.array([R.c[IZ][adj[x, IZ]].sum() for x in Xp])
        fX = np.array([R.c[IX][adj[z, IX]].sum() for z in Zp])
        onesided = (fZ.max() <= 1 / 3 + 1e-9) and (fX.min() >= 1 / 3 - 1e-9)
        line = "  X=ctx%d(%d,+%d) Z=ctx%d(%d,+%d): ||Pi_Z E Pi_X||=%.2e, f_Z on X+ in [%.4f,%.4f], f_X on Z+ in [%.4f,%.4f]%s" % (
            X, sizes[X], psizes[X], Z, sizes[Z], psizes[Z], nrm, fZ.min(), fZ.max(), fX.min(), fX.max(),
            "  ONE-SIDED" if onesided else "")
        if nrm < 1e-9 or onesided:
            # (1) edge formula exact
            e1 = max([abs(G[x, z] - 3 * s[x] * s[z]) for x in IX for z in IZ if adj[x, z]] + [0])
            degX = np.array([sum(1 for x in Xp if adj[z, x]) for z in IZ])  # |N_{X+}(z)| for all z in Z
            dc = R.c[IZ] @ degX - len(Xp) / 3
            degZp = np.array([sum(1 for x in Xp if adj[z, x]) for z in Zp])
            mindeg = degZp.min()
            deg3 = [z for z in Zp if sum(1 for x in Xp if adj[z, x]) == 3]
            deg3rig = all(all(rig[x] for x in Xp if adj[z, x]) for z in deg3)
            nrigX = int(rig[IX].sum())
            line += ("\n     exact/one-sided: edge err %.1e, |f-1/3| max %.1e, sum_z c_z|N_X+(z)| - |X+|/3 = %.1e, min_{Z+} |N_X+| = %d,"
                     " #deg3 = %d (all rigid nbrs: %s), rigid in X = %d, positive sizes of Y,Z = %d,%d") % (
                e1, max(np.abs(fZ - 1 / 3).max(), np.abs(fX - 1 / 3).max()), dc, mindeg, len(deg3), deg3rig, nrigX,
                psizes[Y], psizes[Z])
            if len(Xp) <= 11:
                ok = (nrigX >= 3) and psizes[Y] >= 12 and psizes[Z] >= 12 and len(deg3) > 0
                line += "\n     |X+| <= 11: Lemma P(4) predictions hold: %s" % ok
        out.append(line)
    # D20-7: equality pairs of Theorem 3.53(b)
    for X, Y in itertools.combinations(range(3), 2):
        if sizes[X] > sizes[Y]: X, Y = Y, X
        Z = 3 - X - Y; k = kdim(R, X, Y)
        if k == sizes[X] - 8:
            # cap projector
            w, U = np.linalg.eigh(R.Pi[X] @ R.Pi[Y] @ R.Pi[X]); Scap = U[:, w > 1 - 1e-8]
            Pcap = Scap @ Scap.conj().T - R.P
            errE = max(np.linalg.norm(R.E @ R.V[:, x] - 0.5 * Pcap @ R.V[:, x]) for x in R.I[X])
            nrm = np.linalg.norm(R.Pi[Z] @ R.E @ R.Pi[X], 2)
            out.append("  EQUALITY pair (|X|,|Y|)=(%d,%d), k=%d, third |Z|=%d: max||E g_x - P_cap g_x/2|| = %.1e, ||Pi_Z E Pi_X|| = %.1e, ||Pi_Z P_cap|| = %.1e" % (
                sizes[X], sizes[Y], k, sizes[Z], errE, nrm, np.linalg.norm(R.Pi[Z] @ Pcap, 2)))
        else:
            out.append("  pair (|X|,|Y|)=(%d,%d): k=%d < |X|-8=%d (min-9 = %d)" % (sizes[X], sizes[Y], k, sizes[X] - 8, sizes[X] - 9))
    return out


if __name__ == "__main__":
    for R in base_realizations() + extra_realizations() + split_realizations():
        err, tri = check_real(R)
        print("== %s  d=%d  (realization check err %.1e, triangles %d)" % (R.name, R.D, err, tri))
        for l in analyse(R): print(l)
