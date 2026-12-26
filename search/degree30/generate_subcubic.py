"""Optional solver for the subcubic integer certificates."""
from math import isqrt
from pathlib import Path
import gzip
import json

import clarabel
import numpy as np
from scipy import sparse
from verify_subcubic import build, CASES, verify


def dual(s, regularize=False):
    rows = s.eq + s.pos + [f for b in s.blocks for f in b]
    a, b, d = zip(*[(i, j-1, -v) for i, row in enumerate(rows)
                    for j, v in row.items() if j and v])
    n = len(s.ids)-1
    matrix = sparse.csc_matrix((d, (a, b)), shape=(len(rows), n), dtype=float)
    rhs = np.array([f.get(0, 0) for f in rows], dtype=float)
    cones = [clarabel.ZeroConeT(len(s.eq)), clarabel.NonnegativeConeT(len(s.pos))]
    cones += [clarabel.SecondOrderConeT(3) for _ in s.blocks]
    cfg = clarabel.DefaultSettings()
    cfg.verbose = False
    cfg.max_threads = 1
    if regularize:
        cfg.static_regularization_constant = 1e-7
    result = clarabel.DefaultSolver(sparse.csc_matrix((n, n)), np.zeros(n),
                                    matrix, rhs, cones, cfg).solve()
    w = iter(round(x*10**15) for x in result.z)
    y = [next(w) for _ in s.eq]
    z = [max(0, next(w)) for _ in s.pos]
    blocks = []
    for _ in s.blocks:
        t, a, b = next(w), next(w), next(w)
        blocks.append([max(t, isqrt(a*a+b*b)+1), a, b])
    return y, z, blocks


if __name__ == '__main__':
    out = []
    for case in CASES:
        s = build(*case)
        u = dual(s, regularize=case[1:] == (1, 1, 1, True))
        print(case, len(s.ids), 'upper bound', verify(s, u), flush=True)
        out.append(u)
    filename = Path(__file__).with_name('subcubic.json.gz')
    filename.write_bytes(gzip.compress(json.dumps(out, separators=(',', ':')).encode(), mtime=0))
