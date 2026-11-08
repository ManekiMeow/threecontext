"""H33: the 33-vertex three-context GHZ graph from AG(2,3) (RESULTS.md Section 1.7).

Builds the graph, its Gram matrix and a quantum realization in R^20, in the same convention as Perkel/:

  * context A (the 9 points) is the computational basis: its events are e_1, ..., e_9 and its basis is the identity;
  * the state is psi = (1,...,1, 0,...,0)/3 with nine ones, so every point has probability 1/9;
  * contexts B and C (two copies of the 12 lines) are completed to orthonormal bases of R^20 by Gram-Schmidt with
    the standard basis vectors, as Perkel's `gramsch` does; the 8 completion vectors of each have probability 0.

Run `python3 H33/h33.py` to write H33/H33.npz and verify it. `load` and `verify` are used by min_linf.py too.

File format (numpy .npz; float64, or complex128 for a complex realization; row vectors throughout):
  state        (20,)         psi
  bases        (3, 20, 20)   bases[k, j] is the j-th basis vector |b> of context k (A, B, C); the first n_k rows are
                             the graph's events, the remaining rows complete the basis (probability 0).
                             The amplitudes are <b|psi> = bases[k].conj() @ psi, so U_k = bases[k].conj() is the
                             matrix that maps input amplitudes to the 20 outputs of context k.
  projectors   (3, 20, 20, 20)  projectors[k, j] = |b><b| = outer(bases[k, j], bases[k, j].conj())
  n_events     (3,)          [9, 12, 12]
  labels       (33,) str     event labels, in the order A, B, C (same order as gram and adjacency)
  gram         (33, 33)      <g_u|g_v> of the 33 event vectors as stored (gram = ev.conj() @ ev.T)
  adjacency    (33, 33)      H33 (1 = non-orthogonal pair)
"""
import itertools, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = 20
N_EVENTS = (9, 12, 12)


def graph():
    """Labels, adjacency and the canonical Gram matrix (same vertex order as search/h33.py)."""
    pts = list(itertools.product(range(3), repeat=2))
    lines = []
    for v in [(1, 0), (0, 1), (1, 1), (1, 2)]:
        seen = set()
        for p in pts:
            L = frozenset(((p[0] + t * v[0]) % 3, (p[1] + t * v[1]) % 3) for t in range(3))
            if L not in seen:
                seen.add(L); lines.append((v, L))
    assert len(lines) == 12
    lab = lambda L: "".join(f"{x}{y}" for x, y in sorted(L))
    labels = [f"A:{x}{y}" for x, y in pts] + [f"B:{lab(L)}" for _, L in lines] + [f"C:{lab(L)}" for _, L in lines]
    n = 33
    adj = np.zeros((n, n), dtype=np.int8); G = np.eye(n)
    for i, (v, L) in enumerate(lines):
        for X in (9, 21):                                   # B starts at 9, C at 21
            for a, p in enumerate(pts):
                if p in L:
                    adj[a, X + i] = adj[X + i, a] = 1; G[a, X + i] = G[X + i, a] = 1 / np.sqrt(12)
        for j, (w, M) in enumerate(lines):
            if w == v and j != i:                           # distinct parallel lines, one in B and one in C
                adj[9 + i, 21 + j] = adj[21 + j, 9 + i] = 1; G[9 + i, 21 + j] = G[21 + j, 9 + i] = 0.5
    return np.array(labels), adj, G


def canonical():
    """Perkel-style realization: Cholesky on a pivoted independent set starting with A, then Gram-Schmidt."""
    labels, adj, G = graph()
    order, M = [], np.zeros((0, 0))
    for v in range(33):                                     # greedy: A first (so A -> e_1..e_9), then B, C
        trial = order + [v]
        if np.linalg.matrix_rank(G[np.ix_(trial, trial)], tol=1e-9) == len(trial):
            order = trial
    assert len(order) == D and order[:9] == list(range(9))
    L = np.linalg.cholesky(G[np.ix_(order, order)])         # rows of L realize the chosen 20 events
    vec = np.zeros((33, D)); vec[order] = L
    for v in set(range(33)) - set(order):                   # the rest are fixed by their Gram row
        vec[v] = np.linalg.solve(L, G[order, v])
    vec[np.abs(vec) < 1e-14] = 0.0
    bases = np.zeros((3, D, D)); start = 0
    for k, nk in enumerate(N_EVENTS):
        rows = list(vec[start:start + nk]); start += nk
        for e in np.eye(D):                                  # complete with e_1, e_2, ... (Gram-Schmidt)
            if len(rows) == D:
                break
            r = e - sum((e @ q) * q for q in rows)
            r = r - sum((r @ q) * q for q in rows)           # second pass for accuracy
            if np.linalg.norm(r) > 1e-8:
                rows.append(r / np.linalg.norm(r))
        bases[k] = np.array(rows)
    bases[np.abs(bases) < 1e-14] = 0.0
    state = np.r_[np.ones(9), np.zeros(D - 9)] / 3
    return state, bases


def save(path, state, bases, **extra):
    labels, adj, _ = graph()
    ev = events(bases)
    if np.iscomplexobj(bases) and np.abs(bases.imag).max() == 0:
        bases = bases.real
    np.savez(path, state=state, bases=bases, projectors=np.einsum("kji,kjl->kjil", bases, bases.conj()),
             n_events=np.array(N_EVENTS), labels=labels, gram=ev.conj() @ ev.T, adjacency=adj, **extra)


def load(path):
    z = np.load(path)
    return z["state"], z["bases"]


def events(bases):
    return np.concatenate([bases[k, :nk] for k, nk in enumerate(N_EVENTS)])


def size(x, norm="abs"):
    """|x| (norm="abs"), or max(|Re x|, |Im x|) (norm="reim": the range of a fixed-point complex coefficient)."""
    return np.abs(x) if norm == "abs" else np.maximum(np.abs(np.real(x)), np.abs(np.imag(x)))


def linf(bases, norm="abs"):
    """Largest entry size in the bases that are not the identity (B and C), and in their event vectors alone."""
    return size(bases[1:], norm).max(), size(events(bases)[9:], norm).max()


def verify(state, bases, tol=1e-12):
    """Check that (state, bases) realizes H33 with the required conventions. Returns the maximum error."""
    labels, adj, G = graph()
    err = []
    err.append(abs(np.linalg.norm(state) - 1))
    err.append(np.abs(state - np.r_[np.ones(9), np.zeros(D - 9)] / 3).max())            # state convention
    err.append(np.abs(bases[0] - np.eye(D)).max())                                       # A is the identity
    for k in range(3):
        err.append(np.abs(bases[k].conj() @ bases[k].T - np.eye(D)).max())               # orthonormal bases
    ev = events(bases)
    gram = ev.conj() @ ev.T
    err.append(np.abs(np.abs(gram) - np.abs(G)).max())                                   # |Gram| = |G| (rays)
    p = np.abs(bases.conj() @ state) ** 2                                                # Born probabilities
    want = np.zeros((3, D)); want[0, :9] = 1 / 9; want[1, :12] = 1 / 12; want[2, :12] = 1 / 12
    err.append(np.abs(p - want).max())
    worst = max(err)
    assert worst < tol, f"verification failed, max error {worst:.2e}"
    nonorth = np.abs(gram) > 1e-9
    np.fill_diagonal(nonorth, False)
    assert (nonorth == adj.astype(bool)).all()                                           # orthogonality graph
    return worst


if __name__ == "__main__":
    state, bases = canonical()
    worst = verify(state, bases)
    out = os.path.join(HERE, "H33.npz")
    save(out, state, bases)
    tot, ev = linf(bases)
    print(f"wrote {os.path.relpath(out)}: verified to {worst:.1e}; "
          f"L-infinity of B, C bases {tot:.6f} (events only {ev:.6f})")
    if "-v" in sys.argv:
        np.set_printoptions(linewidth=200, precision=4, suppress=True)
        for k, X in enumerate("ABC"):
            print(f"context {X}:\n{bases[k]}")
