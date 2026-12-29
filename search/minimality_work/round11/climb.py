"""Random search over patterns: python3 climb.py a b seed seconds [start.json].  Guidance only, not exhaustive."""
import numpy as np, sys, time, json
from pair import value
a, b, seed, budget = map(int, sys.argv[1:5]); rng = np.random.default_rng(seed); t0 = time.time(); best = 0; hist = []; SRC = sys.argv[5] if len(sys.argv) > 5 else None
def start():
    top = max(5, -(-3 * max(a, b) // min(a, b)) + 2)
    while True:                                       # start again when the rows fill up before every column has three edges
        G = np.zeros((a, b), bool)
        for _ in range(4000):
            if (G.sum(1) >= 3).all() and (G.sum(0) >= 3).all(): return G
            i, j = rng.integers(a), rng.integers(b); G[i, j] |= G[i].sum() < top and G[:, j].sum() < top
def clean(G):
    v, X = value(G, 1e-7)
    for _ in range(5):
        if X is None: break
        H = G & (abs(X) > 2e-5)
        if (H == G).all(): break
        w, Y = value(H, 1e-7)
        if w < v - 1e-6: break
        G, v, X = H, w, Y
    return G, v, X
while time.time() - t0 < budget:
    G, v, X = clean(np.array(json.load(open(SRC))["G"], bool) if SRC else start()); stall = 0; T = 0.0025 if SRC else 0.004; top = v; topG = G
    while time.time() - t0 < budget and stall < 260:
        H = G.copy(); u = rng.random()
        E = np.argwhere(G); w = np.array([abs(X[i, j]) for i, j in E])
        def drop():
            k = np.argsort(w)[min(len(w) - 1, int(rng.exponential(5)))] if rng.random() < .6 else rng.integers(len(E)); H[tuple(E[k])] = 0
        def add():
            N = np.argwhere(~G); H[tuple(N[rng.integers(len(N))])] = 1
        if u < .3: drop()
        elif u < .55: add()
        else: drop(); add()
        if (H.sum(0) == 0).any() or (H.sum(1) == 0).any(): continue
        H, vh, Y = clean(H)
        if vh > v or rng.random() < np.exp((vh - v) / T): G, v, X = H, vh, Y
        T *= .992
        if v > top + 1e-6: top, topG, stall = v, G, 0
        else: stall += 1
        if top > 1 - 1e-6: break
    hist.append(round(float(top), 5))
    if top > best:
        best = top; json.dump({'size': [a, b], 'value': float(best), 'G': topG.astype(int).tolist()}, open(f'best_{a}_{b}_{seed}.json', 'w'))
    print((a, b), seed, 'end of climb', round(float(top), 6), 'edges', int(topG.sum()), 'best', round(float(best), 6), round(time.time() - t0), 's', flush=True)
    if best > 1 - 1e-6: break
