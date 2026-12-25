"""(Y,Z) pair identity on round-5 synthetic models: with random event bases g_y = Q_Y U_Y, g_z = Q_Z U_Z,
G = (<g_y|g_z>), K = (<g_y|Pi_A|g_z>): G + 2K = 3 s_Y s_Z^T + <P_R g_y|(1 + 2 l l^*)|P_R g_z>, rank <= 3."""
import os, sys, io, contextlib
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, "/home/user/threecontext/search/minimality_work/round5/eightplanes")
with contextlib.redirect_stdout(io.StringIO()):
    import check_tail as ct
ct.rng = rng = np.random.default_rng(5)
worst = 0; svs = []
for td in (3, 4, 5):
    for rep in range(4):
        d, psi, l, QA, QY, QZ, PYR, PZR = ct.synth(td)
        PA = QA @ QA.conj().T
        U = lambda n: np.linalg.qr(rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n)))[0]
        gY = QY @ U(11); gZ = QZ @ U(11)
        G = gY.conj().T @ gZ; K = gY.conj().T @ PA @ gZ
        sY = gY.conj().T @ psi; sZ = gZ.conj().T @ psi            # complex here (no positivity needed)

        tail = (PYR @ gY).conj().T @ (np.eye(d) + 2 * np.outer(l, l.conj())) @ (PZR @ gZ)
        Mx = 3 * np.outer(sY, sZ.conj()) + tail
        worst = max(worst, abs(G + 2 * K - Mx).max())
        svs.append(np.linalg.svd(G + 2 * K, compute_uv=False)[2:5])
print("max |G + 2K - (3 s s^T + tail form)| = %.2e over %d models" % (worst, len(svs)))
print("singular values 3..5 of G+2K (max over models):", np.max(np.array(svs), axis=0))
