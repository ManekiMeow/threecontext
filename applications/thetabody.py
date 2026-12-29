"""Semidefinite programs over the theta body TH(G) of an exclusivity graph G = complement(H).

A behaviour p (one probability per event) has a quantum realization with projective events that are orthogonal
whenever they are exclusive, in some dimension, if and only if p lies in

    TH(G) = { p : exists X >= 0 (PSD, (n+1) x (n+1)), X_00 = 1, X_0i = X_ii = p_i, X_ij = 0 for exclusive i != j }

(Cabello, Severini and Winter).  Here H is the non-orthogonality graph, so i != j are exclusive iff they are not
adjacent in H.  All programs below are over this set, so they hold in every dimension and for mixed states.
"""
import numpy as np, cvxpy as cp


def moment(adj, scale=1.0):
    """A PSD variable with the zero pattern of TH(G); returns (X, constraints, p) with p = diag part.
    `scale` is X_00 (a cvxpy expression or number), for sub-normalized components."""
    n = len(adj)
    X = cp.Variable((n + 1, n + 1), symmetric=True)
    cons = [X >> 0, X[0, 0] == scale]
    cons += [X[0, i + 1] == X[i + 1, i + 1] for i in range(n)]
    iu, ju = np.where(np.triu(1 - adj, 1))
    if len(iu):
        cons += [X[iu + 1, ju + 1] == 0]
    return X, cons, cp.diag(X)[1:]


def solve(prob):
    try:
        prob.solve(solver=cp.CLARABEL)
    except Exception:
        prob.solve(solver=cp.SCS, eps=1e-9, max_iters=200000)
    return prob.value


def event_range(adj, i, s=None, sense="max"):
    """Largest (or smallest) probability of event i over TH(G), subject to sum(p) >= s."""
    X, cons, p = moment(adj)
    if s is not None:
        cons.append(cp.sum(p) >= s)
    obj = cp.Maximize(p[i]) if sense == "max" else cp.Minimize(p[i])
    return solve(cp.Problem(obj, cons))


def guess(adj, context, s=None, p_obs=None):
    """Largest probability with which an adversary holding quantum side information guesses the outcome of one
    context.  The outcomes are the events of `context` and one extra outcome 'none of them'.

    The adversary's measurement splits the behaviour into sub-normalized components X^(a), one per guess a, each in
    the cone over TH(G).  Constraints: either the total score sum_i p_i >= s, or the full behaviour equals p_obs.
    Returns the guessing probability; the min-entropy is -log2 of it."""
    n = len(adj); comps = []; cons = []; obj = 0
    for a in list(context) + [None]:
        q = cp.Variable(nonneg=True)
        X, c, p = moment(adj, q)
        cons += c; comps.append((q, p))
        obj += p[a] if a is not None else q - cp.sum(p[list(context)])
    cons.append(sum(q for q, _ in comps) == 1)
    total = sum(p for _, p in comps)
    if p_obs is not None:
        cons.append(total == p_obs)
    if s is not None:
        cons.append(cp.sum(total) >= s)
    return solve(cp.Problem(cp.Maximize(obj), cons))


def guess_sym(adj, orbits, context, s=None, p_obs=None):
    """Same as `guess`, for a context that is one orbit of a group of automorphisms of H that preserves every set
    in `orbits` (a partition of the events).  The optimum can then be taken covariant: the components for the
    guesses a in the context are the images of one component under the group, and the 'none' component is
    invariant.  Only two PSD blocks are needed, and the behaviour constraint becomes one equation per orbit."""
    m = len(context); a0 = context[0]
    q1, q0 = cp.Variable(nonneg=True), cp.Variable(nonneg=True)
    X1, c1, p1 = moment(adj, q1)
    X0, c0, p0 = moment(adj, q0)
    cons = c1 + c0 + [m * q1 + q0 == 1]
    obj = m * p1[a0] + q0 - cp.sum(p0[list(context)])
    for O in orbits:
        O = list(O)
        tot = m * cp.sum(p1[O]) + cp.sum(p0[O])          # sum over the orbit of the total behaviour
        if p_obs is not None:
            cons.append(tot == float(np.sum(np.asarray(p_obs)[O])))
    if s is not None:
        cons.append(m * cp.sum(p1) + cp.sum(p0) >= s)
    return solve(cp.Problem(cp.Maximize(obj), cons))
