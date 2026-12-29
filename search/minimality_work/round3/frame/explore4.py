"""(10,11,29): pair weights (M_B)_ab, (M_C)_ab, (E_A)_ab normalized by s_a s_b; coverage counts."""
from flib import *
np.set_printoptions(precision=3, suppress=True, linewidth=170)
R = load("10_11_29"); Adj, G = adjacency(R)
a = 0; B, C = 1, 2
I = R.I[a]; VA = R.V[:, I]; s = np.real(VA.conj().T @ R.psi)
co = lambda M: VA.conj().T @ M @ VA
MB, MC, EA = co(R.Pi[B]), co(R.Pi[C]), co(R.E)
S = np.outer(s, s)
covB = Adj[np.ix_(I, R.I[B])].astype(int); covC = Adj[np.ix_(I, R.I[C])].astype(int)
nB = covB @ covB.T; nC = covC @ covC.T
print("pair  MB/ss  MC/ss  EA/ss  (MB+MC)/ss  #B #C")
for x, w in itertools.combinations(range(10), 2):
    print("%d,%d  %6.3f %6.3f %6.3f  %6.3f   %d %d" % (x, w, (MB[x, w] / S[x, w]).real, (MC[x, w] / S[x, w]).real,
          (EA[x, w] / S[x, w]).real, ((MB[x, w] + MC[x, w]) / S[x, w]).real, nB[x, w], nC[x, w]))
print("imag parts max:", np.abs(MB.imag).max(), np.abs(MC.imag).max())
print("diag pi_B:", np.real(np.diag(MB)), "\ndiag pi_C:", np.real(np.diag(MC)))
print("f_B(a):", covB @ R.c[R.I[B]], "\nf_C(a):", covC @ R.c[R.I[C]])
print("deg_B(a):", covB.sum(1), " deg_C(a):", covC.sum(1))
print("c_B:", R.c[R.I[B]])
