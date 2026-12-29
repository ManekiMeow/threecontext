"""Positive configurations with all hypotheses except the sizes: signs and positive semidefiniteness of every audited row,
and comparison with the direct value."""
import sys

import numpy as np

import load  # sets the path
from compare import run
from config import Config


def from_gram(sizes, G, name):
    n = sum(sizes)
    G = np.array(G, float)[:n, :n]
    D = G[: sizes[0], : sizes[0]].trace()
    ctx, k = [], 0
    for s in sizes:
        ctx.append(list(range(k, k + s)))
        k += s
    edges = [(i, j) for i in range(n) for j in range(i + 1, n) if G[i, j]]
    assert np.linalg.eigvalsh(G / D)[0] > -1e-13
    return Config(ctx, edges, G / D, name)


def examples():
    from audit_h33 import h33, refined_h33
    from control import asymmetric_h33

    return {"h33": h33, "asym": asymmetric_h33, "refined": refined_h33}


if __name__ == "__main__":
    which = sys.argv[1]
    sizes, G = examples()[which]()
    c = from_gram(sizes, G, which)
    st = run(c, positive=True)
    print("deviations:", [k for k, a in st.items() if a[4] > 1e-9])
    print("negative:", [(k, a[5]) for k, a in st.items() if k[2] != "E" and a[5] < -1e-9])
