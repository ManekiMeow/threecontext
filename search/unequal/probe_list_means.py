"""Reoptimize only mixed class products at a saved numerical proposal.

No graph feasibility conclusion follows from this small SDP. The other
coordinates are fixed, including any errors in them. See JOINT_LIST_MEANS.md.
"""

import argparse

import clarabel as cl
import numpy as np
from scipy import sparse

import joint_list_frames
import joint_list_means
import joint_list_variance
import joint_quotient
import probe_five
from joint_spectral import degrees


def assemble(s):
    groups = {o: degrees(v) for o, v in s.views.items()}
    blocks = {"V": list(joint_list_variance.split(s).values())}
    means = joint_list_means.apply(s)
    blocks["L"] = [v for k, v in means.items() if isinstance(k, tuple)]
    blocks["Q"] = [means["all"]]
    blocks["F"] = [means["frame"]]
    blocks["K"] = list(joint_list_frames.apply(s).values())
    start = len(s.blocks)
    for o in s.views:
        mixed = joint_quotient.cross(s, "full", o, groups)
        joint_quotient.resolve(s, "full", o, groups, mixed)
    blocks["R"] = s.blocks[start:]
    return blocks


def entries(M, x, cols, scale):
    """Fixed part, coefficient matrix for changes, and identity in svec order."""
    n = len(M)
    p = n * (n + 1) // 2
    table = np.zeros((p, len(cols)))
    v = np.zeros(p)
    eye = np.zeros(p)
    k = 0
    for j in range(n):
        for i in range(j + 1):
            factor = (1.0 if i == j else 2**0.5) / scale
            for z, c in M[i][j].items():
                if z in cols:
                    table[k, cols[z]] += factor * c
                v[k] += factor * c * x[z]
            eye[k] = int(i == j)
            k += 1
    return table, v, eye, n


def trial(blocks, names, only_variance):
    parts = [(k, row) for k in names for row in blocks[k]]
    A = np.vstack([v[0] for _, v in parts])
    b = np.concatenate([v[1] for _, v in parts])
    t = np.concatenate([v[2] * int(not only_variance or k == "V") for k, v in parts])
    cones = [cl.PSDTriangleConeT(v[3]) for _, v in parts]
    # Remove invisible directions. Exact ranks for V are checked separately.
    U, values, _ = np.linalg.svd(A, full_matrices=False)
    rank = int((values > 1e-8).sum())
    K = sparse.csc_matrix(np.column_stack([-U[:, :rank], -t]))
    c = np.zeros(rank + 1)
    c[-1] = 1
    options = cl.DefaultSettings()
    options.verbose = False
    options.max_threads = 1
    sol = cl.DefaultSolver(sparse.csc_matrix((len(c), len(c))), c, K, b, cones, options).solve()
    print(names, "shift", "V" if only_variance else "all", "rank", rank, sol.status, end=" ")
    if sol.status in (cl.SolverStatus.Solved, cl.SolverStatus.AlmostSolved):
        print(f"primal {sol.obj_val:.8g} dual {sol.obj_val_dual:.8g}", flush=True)
    else:
        print("no estimate", flush=True)
    return sol


def report(s, x):
    groups = assemble(s)
    cols = {k: i for i, k in enumerate(j for label, j in s.ids.items() if label[0] == "quotient")}
    if len(x) != len(s.ids):
        raise ValueError("unexpected new coordinates")
    scales = {"F": 20, "K": 400}
    blocks = {
        label: [entries(M, x, cols, scales.get(label, 1)) for M in matrices]
        for label, matrices in groups.items()
    }
    for name in ("V", "VL", "VQ", "VQF", "VLQF"):
        trial(blocks, name, True)
    for name in ("R", "RQ", "RQF", "VLQF", "K", "VK", "VLQFK", "Q", "QF", "L"):
        trial(blocks, name, False)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("case", choices=("YZ", "XYZ"))
    p.add_argument("--file")
    args = p.parse_args()
    report(*probe_five.load(args.case, args.file))
