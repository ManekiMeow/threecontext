import json, sys, numpy as np, time
from pair import value
f, part, parts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); G = np.array(json.load(open(f))['G'], bool); v0, X = value(G, 1e-7); t0 = time.time()
E = [tuple(e) for e in np.argwhere(G)]; N = [tuple(e) for e in np.argwhere(~G)]
mv = [((), (n,)) for n in N] + [((e,), ()) for e in E] + [((e,), (n,)) for e in E for n in N]; best = (0, None); done = 0
for e, n in mv[part::parts]:
    H = G.copy()
    for x in e: H[x] = 0
    for x in n: H[x] = 1
    if (H.sum(0) == 0).any() or (H.sum(1) == 0).any(): continue
    v, _ = value(H, 1e-6); done += 1
    if v > best[0]: best = (v, (e, n))
print('base', round(v0, 6), 'changes tested', done, 'of', len(mv[part::parts]), 'best', round(best[0], 6), best[1], round(time.time() - t0), 's')
