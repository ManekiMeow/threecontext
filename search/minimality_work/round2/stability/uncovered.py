from lib import *
from itertools import combinations
np.set_printoptions(precision=4, suppress=True, linewidth=160)
R = certified("10_11_29")
Adj, G = adj(R)
A, B, C = R.I
s = np.sqrt(R.c)
NB = Adj[np.ix_(A, B)]; NC = Adj[np.ix_(A, C)]
MB = (R.V[:, A].conj().T @ R.Pi[1] @ R.V[:, A]).real
MC = (R.V[:, A].conj().T @ R.Pi[2] @ R.V[:, A]).real
EA = (R.V[:, A].conj().T @ R.E @ R.V[:, A]).real
print("c_A*9:", 9 * R.c[A])
print("deg_B(a):", NB.sum(1), " deg_C(a):", NC.sum(1))
print("B nbhds in A:", [list(np.where(NB[:, j])[0]) for j in range(len(B))])
print("c_B*9:", 9 * R.c[B])
for i, j in combinations(range(10), 2):
    if not (NB[i] & NB[j]).any():
        print("pair", i, j, "no common B-nbr; MB %.4f MC %.4f E %.4f  (3/4)ss %.4f  c_i+c_j=%.4f; common C nbrs %d, mass %.4f" % (
            MB[i, j], MC[i, j], EA[i, j], .75 * s[A][i] * s[A][j], R.c[A][i] + R.c[A][j], (NC[i] & NC[j]).sum(), R.c[C][NC[i] & NC[j]].sum()))
# which pairs have common nbr in both
both = sum(1 for i, j in combinations(range(10), 2) if (NB[i] & NB[j]).any() and (NC[i] & NC[j]).any())
print("pairs covered by both:", both)
print("E_AA eigenvalues:", np.linalg.eigvalsh(EA))
print("Frobenius^2 of E_AA:", (EA**2).sum(), " vs 1/4 total;  ||E g_a||^2:", [(np.linalg.norm(R.E @ R.V[:, a])**2) for a in A])
