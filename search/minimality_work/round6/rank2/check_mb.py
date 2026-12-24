"""Checks of MB (matching bound) and LC (light cone), NOTES.md entry 4, on all 10-event contexts of the test
realizations of round3/verify-d20/rlz.py (base, extra, split; events of probability 0 skipped as there).
For each (A, X): Y_X = Pi_A Pi_X Pi_A - Pi_A/4 - (3/4)P; D_X-edge identity <g_a|Y_X|g_a'> = -(3/4) s_a s_a';
sum_a <g_a||Y_X||g_a> = tr|Y_X|; maximum matching M of D_X (networkx); MB: tr|Y_X| >= (3/2) sum_M sqrt(c c') >= (m-1)/6;
Cauchy-Schwarz step |<g_a|Y|g_a'>| <= sqrt(k_a k_a') on all pairs; LC: if all kappa_j < 1/2, timelike events are
D_X-independent (reported; vacuous if no such pair).
Run: OMP_NUM_THREADS=1 python3 check_mb.py"""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
sys.path.insert(0, '/home/user/threecontext/search/minimality_work/round3/verify-d20')
import numpy as np, networkx as nx
from rlz import base_realizations, extra_realizations, split_realizations, fix_phases

def absop(Y):
    w, V = np.linalg.eigh((Y + Y.conj().T) / 2); return (V * np.abs(w)) @ V.conj().T, w

worst = dict(dedge=0, trace=0, cs=0)
n_cases = 0; mb_ok = True; lc_cases = 0
for R in base_realizations() + extra_realizations() + split_realizations():
    R = fix_phases(R)
    G = R.V.conj().T @ R.V; adj = np.abs(G) > 1e-9
    for k in range(3):
        A = R.I[k]
        if len(A) != 10 or R.c[A].min() < 1e-12: continue
        for X in [j for j in range(3) if j != k]:
            PA, PX, P = R.Pi[k], R.Pi[X], R.P
            Y = PA @ PX @ PA - PA / 4 - 0.75 * P
            aY, w = absop(Y)
            VA = R.V[:, A]; s = np.sqrt(R.c[A])
            YA = VA.conj().T @ Y @ VA; kk = np.real(np.diag(VA.conj().T @ aY @ VA))
            worst['trace'] = max(worst['trace'], abs(kk.sum() - np.abs(w).sum()))
            NX = [set(j for j in R.I[X] if adj[a, j]) for a in A]
            Dg = nx.Graph(); Dg.add_nodes_from(range(10))
            for i in range(10):
                for j in range(i + 1, 10):
                    worst['cs'] = max(worst['cs'], abs(YA[i, j]) - np.sqrt(kk[i] * kk[j]))
                    if not (NX[i] & NX[j]):
                        Dg.add_edge(i, j)
                        worst['dedge'] = max(worst['dedge'], abs(YA[i, j] + 0.75 * s[i] * s[j]))
            M = nx.max_weight_matching(Dg, maxcardinality=True); m = len(M)
            lhs = np.abs(w).sum(); mid = 1.5 * sum(np.sqrt(R.c[A][i] * R.c[A][j]) for i, j in M)
            ok = lhs >= mid - 1e-12 and mid >= (m - 1) / 6 - 1e-12
            mb_ok &= ok; n_cases += 1
            # principal cosines of (A', X')
            Ap = VA - np.outer(R.psi, R.psi.conj() @ VA)
            u, sv, vh = np.linalg.svd(Ap, full_matrices=False); Ap = u[:, sv > 1e-9]
            kap2 = np.linalg.eigvalsh(Ap.conj().T @ PX @ Ap)
            if kap2.max() < 0.25 - 1e-12:
                lc_cases += 1
                T = [i for i in range(10) if np.linalg.norm(PX @ VA[:, i]) ** 2 > 0.25 + 1e-12]
                indep = all(not Dg.has_edge(i, j) for i in T for j in T if i < j)
                print("   LC case:", R.name, k, X, "timelike", T, "independent", indep)
            print("%-48s A=%d X=%d |D_X edges|=%2d m=%d  tr|Y|=%.4f  (3/2)sum sqrt(cc')=%.4f  (m-1)/6=%.4f %s" % (
                R.name[:48], k, X, Dg.number_of_edges(), m, lhs, mid, (m - 1) / 6, "OK" if ok else "FAIL"))
print("cases:", n_cases, "MB all OK:", mb_ok, " LC cases:", lc_cases)
print("max errors: D-edge identity %.2e, sum k_a = tr|Y| %.2e, CS slack (should be <= 0) %.2e" % (
    worst['dedge'], worst['trace'], worst['cs']))
