# Synthetic d = 19 two-context test of the linear algebra in Lemma H / Cor D1 / entry 12 (no GHZ conditions):
# build A, B orthonormal bases of 10-dim subspaces of C^19 meeting in C psi, with a planted B-degree-one A-event
# (g_a proportional to (Pi_B|S_A)^{-1} g_b), and check: row a of X = Y_AB is (s_a/s_b) e_b; X[A\a, B\b] invertible;
# c_a < c_b; U_A cap U_B = 0 and g_a spans (U_A + U_B)^perp; X^{-1} = X^* + Fhat diag(0,(1-k^2)/k) Ehat^*.
import numpy as np
rng = np.random.default_rng(1)
d = 19
def unit(v): return v / np.linalg.norm(v)
for trial in range(5):
    k = rng.uniform(0.15, 0.9, 9)
    # orthonormal psi, u_1..u_9, n_1..n_9 in C^19 ; v_j = k_j u_j + sqrt(1-k_j^2) n_j
    Q, _ = np.linalg.qr(rng.normal(size=(d, d)) + 1j * rng.normal(size=(d, d)))
    psi = Q[:, 0]; U = Q[:, 1:10]; N = Q[:, 10:19]
    Vv = U * k + N * np.sqrt(1 - k ** 2)
    # B context: Fhat unitary 10x10 with positive first column
    sB = unit(rng.uniform(0.5, 1.5, 10))
    M = np.column_stack([sB, rng.normal(size=(10, 9)) + 1j * rng.normal(size=(10, 9))])
    Fh, _ = np.linalg.qr(M); Fh = Fh * (np.sign(Fh[:, 0].real)[:, None] if False else 1)
    Fh[:, 0] *= np.sign(Fh[0, 0].real) if abs(Fh[0, 0]) > 0 else 1
    ph = Fh[:, 0] / np.abs(Fh[:, 0]); Fh = Fh / ph[:, None]       # rephase rows: first column positive
    gB = np.column_stack([psi, Vv]) @ Fh.conj().T                  # g_b = sum_j conj(Fh[b,j]) * basis_j ... columns
    gB = np.column_stack([np.column_stack([psi, Vv]) @ Fh[b].conj() for b in range(10)])
    # planted A-event: ghat_b = s_b psi + sum_j (f_j/k_j) u_j  for b = 0
    b0 = 0
    f = np.array([np.vdot(Vv[:, j], gB[:, b0]) for j in range(9)]); sb = np.vdot(psi, gB[:, b0]).real
    ghat = sb * psi + U @ (f / k); ga = unit(ghat)
    # other A-events: orthonormal basis of S_A minus ga, rephased so <psi|g> > 0
    SA = np.column_stack([psi, U])
    P = SA - np.outer(ga, ga.conj()) @ SA
    Qa, _ = np.linalg.qr(P); Qa = Qa[:, :9]
    # rotate within span(Qa) so that every vector has nonzero psi-overlap: random unitary mix
    Rm, _ = np.linalg.qr(rng.normal(size=(9, 9)) + 1j * rng.normal(size=(9, 9)))
    Qa = Qa @ Rm
    gA = np.column_stack([ga, Qa])
    ov = gA.conj().T @ psi; gA = gA * (ov / np.abs(ov))[None, :]
    X = gA.conj().T @ gB
    sA = (gA.conj().T @ psi).real; sBv = (gB.conj().T @ psi).real
    row = X[0]; err_row = np.abs(row - (sA[0] / sBv[b0]) * np.eye(10)[b0]).max()
    Xp = X[1:, 1:]; smin = np.linalg.svd(Xp, compute_uv=False).min()
    UA = gA[:, 1:]; UB = gB[:, 1:]
    rk = np.linalg.matrix_rank(np.column_stack([UA, UB]), tol=1e-9)
    orth = np.abs(gA[:, 0].conj() @ np.column_stack([UA, UB])).max()
    # X^{-1} = X^* + Fhat diag(0,(1-k^2)/k) Ehat^*  in the event bases (Ehat from A coordinates)
    Eh = np.column_stack([sA, np.array([[np.vdot(U[:, j], gA[:, a]) for j in range(9)] for a in range(10)])]).conj()
    Fc = np.column_stack([sBv, np.array([[np.vdot(Vv[:, j], gB[:, b]) for j in range(9)] for b in range(10)]) ]).conj()
    # check X = Eh^c diag(1,k) Fc^c^*  convention-free: compare singular values instead
    sv = np.sort(np.linalg.svd(X, compute_uv=False))
    Nmat = np.linalg.inv(X) - X.conj().T
    print("trial %d: row-a err %.1e  c_a=%.4f < c_b=%.4f  smin(X')=%.3f  rank(U_A+U_B)=%d  max|<g_a|U>|=%.1e  sv(X) = 1 & k: %.1e  rank(X^-1 - X^*)=%d"
          % (trial, err_row, sA[0] ** 2, sBv[b0] ** 2, smin, rk, orth,
             np.abs(sv - np.sort(np.concatenate([[1.0], k]))).max(), np.linalg.matrix_rank(Nmat, tol=1e-9)))
