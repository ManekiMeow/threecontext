"""Compare the rows of the certificate models with literal sums on formal examples.

Usage: compare.py CASE GRAPHCASE GRAPHSEED RNGSEED [families]
"""
import sys, pickle, time
import numpy as np
from world import *
from direct import Direct, SHAPE

case, gc, gs, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
only = sys.argv[5].split(",") if len(sys.argv) > 5 else None
HERE = "./"
m = pickle.load(open(HERE + f"model_{case}.pkl", "rb"))
adj = load_graphs()[gc, gs]
w = formal(adj, SHAPE, np.random.default_rng(seed))
w.check()
d = Direct(w, m["views"])
ids = m["ids"]
rows = m["rows"]

# the observed profiles belong to the catalogue
for o, v in m["views"].items():
    known = {(col, e, c) for c, col, e, *_ in v}
    seen = {(k[0], k[1], k[2]) for k in w.pair_data(o)}
    assert seen <= known, ("profile outside catalogue", o, list(seen - known)[:3])

def ev(form):
    return sum(c * w.value(ids[i]) for i, c in form.items() if c)

def evb(block):
    n = len(block)
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            M[i, j] = ev(block[i][j])
    return M

tot = {}
worst = {}
absw, small = {}, {}
def cmp(tag, got, want):
    got, want = np.asarray(got, float), np.asarray(want, float)
    assert got.shape == want.shape, (tag, got.shape, want.shape)
    err = np.abs(got - want).max() if got.size else 0.0
    scale = max(1.0, np.abs(want).max()) if got.size else 1.0
    tot[tag] = tot.get(tag, 0) + got.size
    worst[tag] = max(worst.get(tag, 0), err / scale)
    absw[tag] = max(absw.get(tag, 0), err)
    nz = np.abs(want)[np.abs(want) > 1e-9]
    small[tag] = min(small.get(tag, 1e9), nz.min() if nz.size else 1e9)
    if err / scale > 1e-8:
        bad = np.argwhere(np.abs(got - want) > 1e-8 * scale)
        print("MISMATCH", tag, len(bad), "entries, first", bad[:5].tolist(), got[tuple(bad[0])], want[tuple(bad[0])])

def want(name):
    return only is None or name in only

def psd(tag, M):
    e = np.linalg.eigvalsh(M)
    return e[0] / max(1, e[-1])

t0 = time.time()
# base pair tables (all views, all orientations)
if want("base"):
    for o, v in m["views"].items():
        for c, col, e, r, g, cells, pr in v:
            rr, gg, labels, prj = w.pair_gram(o, (col, e, c))
            # order of columns of g is not necessarily mine: match through labels
            idx = [0, 1, 2] + [3 + labels.index(x) for x in cells]
            tail = sorted(pr.items(), key=lambda z: z[1])
            idx += [prj[k] for k, _ in tail]
            cmp("base pair tables", evb(g), gg[np.ix_(idx, idx)])
            cmp("base frequencies", [ev(r)], [rr])

if want("neighbors"):
    R = rows["joint_neighbors", "apply"]["blocks"]
    cmp("joint_neighbors.py:118", evb(R[0]), d.neighbors_vector())
    cmp("joint_neighbors.py:124", evb(R[1]), d.neighbors_scalar(0))
    cmp("joint_neighbors.py:124", evb(R[2]), d.neighbors_scalar(2))
    R = rows["joint_neighbors", "weighted"]
    pos = [ev(f) for f in R["pos"]]
    k = 0
    b = 0
    lo = 1e9
    for x in (0, 2):
        for al, be in d.weights(x):
            B, P = d.weighted(x, al, be)
            cmp("joint_neighbors.py:153", evb(R["blocks"][b]), B)
            lo = min(lo, psd("", B))
            b += 1
            cmp("joint_neighbors.py:148/152", pos[k:k + len(P)], P)
            assert P.min() > -1e-12
            k += len(P)
    assert k == len(pos) and b == len(R["blocks"])
    print("  weighted count blocks: min eig ratio", lo, "min scalar", min(pos))

if want("projection"):
    R = rows["joint_neighbor_projection", "apply"]["blocks"]
    tgs = list(d.projection_targets())
    assert len(tgs) == len(R)
    for tg, B in zip(tgs, R):
        cmp("joint_neighbor_projection.py:154", evb(B), d.projection(tg))

if want("center"):
    R = rows["joint_neighbor_center", "apply"]["blocks"]
    for x, B in zip((0, 2), R):
        E = d.center(x)
        cmp("joint_neighbor_center.py:57", evb(B), E)
        assert psd("", E) > -1e-12
    assert len(R) == 2

if want("frame"):
    R = rows["joint_neighbor_frame", "apply"]
    cmp("joint_neighbor_frame.py:58 (E)", [ev(f) for f in R["eq"]], np.zeros(len(R["eq"])))
    b = 0
    for x in (0, 2):
        for al, be in d.weights(x):
            E = d.frame_weighted(x, al, be)
            cmp("joint_neighbor_frame.py:145", evb(R["blocks"][b]), E)
            assert psd("", E) > -1e-12
            b += 1
    cmp("joint_neighbor_frame.py:203", evb(R["blocks"][b]), d.frame(41))
    assert b + 1 == len(R["blocks"])

if want("root"):
    R = rows["joint_neighbor_root", "apply"]
    cmp("joint_neighbor_root.py:62 (E)", [ev(f) for f in R["eq"]], np.zeros(len(R["eq"])))
    for x, B in zip((0, 2), R["blocks"]):
        E = d.rooted(x)
        cmp("joint_neighbor_root.py:122", evb(B), E)
        assert psd("", E) > -1e-12
    cmp("joint_neighbor_root.py:29", evb(R["blocks"][2]), d.state_counts())
    assert len(R["blocks"]) == 3

OR = sorted({(10, 10, 11), (10, 11, 10), (11, 10, 10)})
if want("rectangles"):
    R = rows["joint_rectangles", "apply"]["blocks"]
    b = 0
    for o in OR:
        for cross in (0, 1):
            if cross and o[1] > o[2]:
                continue
            for which in ["count", "i", "z"] + (["w"] if cross and o[1] < o[2] else []):
                E = d.rectangles(o, cross, which)
                cmp("joint_rectangles.py:111", evb(R[b]), E)
                assert psd("", E) > -1e-12
                b += 1
    assert b == len(R), (b, len(R))
    S = rows["joint_rectangles", "split"]
    cmp("joint_rectangles.py:164 (E)", [ev(f) for f in S["eq"]], np.zeros(len(S["eq"])))
    P = [ev(f) for f in S["pos"]]
    tot["joint_rectangles.py:158 (P sign)"] = len(P)
    worst["joint_rectangles.py:158 (P sign)"] = max(0, -min(P))
    print("  split pieces: min", min(P), "max", max(P), "nonzero", sum(x > 1e-12 for x in P))

if want("rectangle_cov"):
    R = rows["joint_rectangle_cov", "apply"]["blocks"]
    b = 0
    for o in OR:
        for cross in (0, 1):
            if cross and o[1] > o[2]:
                continue
            for E in d.rectangle_cov(o, cross):
                cmp("joint_rectangle_cov.py:113" if cross else "joint_rectangle_cov.py:130", evb(R[b]), E)
                assert psd("", E) > -1e-12
                b += 1
    assert b == len(R), (b, len(R))

if want("terminal"):
    R = rows["joint_terminal", "apply"]["blocks"]
    for o, B in zip([(10, 10, 11), (10, 11, 10)], R, strict=True):
        E, labs = d.terminal(o)
        cmp("joint_terminal.py:81", evb(B), E)
        assert psd("", E) > -1e-12
    R = rows["joint_terminal_projection", "apply"]
    assert R["args"][1] == {"mode": "degree"}
    for o, B in zip([(10, 10, 11), (10, 11, 10)], R["blocks"], strict=True):
        E, labs = d.terminal_projection(o, "degree")
        cmp("joint_terminal_projection.py:105", evb(B), E)

if want("harmonic"):
    R = rows["joint_harmonic", "apply"]["blocks"]
    b = 0
    for o in [(10, 10, 11), (10, 11, 10)]:
        E = d.harmonic(o)
        for key in sorted(E, key=lambda k: (k[0], k[1], k[2], -1 if k[3] is None else k[3])):
            cmp("joint_harmonic.py:121", evb(R[b]), E[key])
            b += 1
    assert b == len(R), (b, len(R))

if want("tensor"):
    from itertools import combinations_with_replacement
    R = rows["joint_tensor", "apply"]
    assert R["args"][0] == ("four",)
    E, classes, ker = d.tensor(41)
    forms = [("P", 0), ("Q", 0), ("P", 1), ("Q", 1), ("P", 2), ("Q", 2), ("F", 0)]
    main = list(forms)
    forms.append(("T", 0))
    tests = list(combinations_with_replacement(forms, 2))
    for i in (0, 2):
        more = [("M", i), ("N", i)]
        tests += list(combinations_with_replacement(more, 2))
        tests += [(a, b) for a in more for b in main + [("J", 0)] if b != ("Q", i)]
    assert len(tests) == len(R["blocks"])
    for tst, B in zip(tests, R["blocks"]):
        cmp("joint_tensor.py:159", evb(B), E[tst])

for k in tot:
    print(f"  {k:42s} {tot[k]:8d} entries  max rel. deviation {worst[k]:.1e}  abs {absw.get(k, worst[k]):.1e}  smallest nonzero |entry| {small.get(k, 0):.1e}")
print(case, gc, gs, seed, "done", round(time.time() - t0, 1), "s")
