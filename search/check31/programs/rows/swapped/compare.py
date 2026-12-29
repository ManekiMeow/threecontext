"""Evaluate all audited rows on a configuration and compare with the directly computed claims."""
import sys
import time
from collections import Counter, defaultdict

import numpy as np

from claims import Claims
from evalcoord import Values
from load import audited, make


def table(s):
    """Fixes of loop parameters that are not visible as locals: iteration numbers and partner columns."""
    counter = Counter()
    for kind, f, l, row, loc, idx in audited(s, full=True):
        if (f, l) == ("joint_incidence.py", 59):
            k = (loc["o"], loc["d"], idx)
            loc["_iter"] = counter[k]
            counter[k] += 1
        if (f, l) == ("joint_swapped.py", 363):
            k = (loc["o"], loc["key"])
            loc["_sign"] = (1, -1)[counter[k]]
            counter[k] += 1
        if (f, l) == ("joint_incidence.py", 219):
            names = {}
            for p in s.views[loc["o"]].rows(0, loc["d"]):
                names.setdefault((p.counts[1][2], p.counts[2][2]))
            loc["_columns"] = list(names)
        yield kind, f, l, row, loc, idx


def run(cfg, records=None, positive=False, verbose=True, bank=None):
    t0 = time.time()
    V = Values(cfg)
    if bank is None:
        s = make(records or V.records(), shape=tuple(sorted(cfg.sizes())))
    else:
        s = bank
    assert V.records() <= {(o, k[0][1], bool(k[1]), k[2]) for o, v in s.views.items() for k in v.pairs}, "profile outside the catalogue"
    val = V.assign(s)
    C = Claims(V)
    n = len(s.ids)
    x = np.full(n, np.nan)
    for i, y in val.items():
        x[i] = y
    ev = lambda form: sum(c * x[i] for i, c in form.items() if c)
    mag = lambda form: sum(abs(c * x[i]) for i, c in form.items() if c)
    stats = defaultdict(lambda: [0, 0, 0, 0.0, 0.0, np.inf])  # rows, nonzero rows, entries, max |claim|, max rel dev, min value / eigenvalue
    for kind, f, l, row, loc, idx in table(s):
        st = stats[f, l, kind]
        st[0] += 1
        if kind == "E":
            v, m = ev(row), mag(row)
            assert not np.isnan(v), (f, l)
            st[2] += 1
            st[1] += m > 1e-12
            st[3] = max(st[3], m)
            st[4] = max(st[4], abs(v) / (1 + m))
            continue
        claim = C.TABLE[f, l](C, loc, idx)
        if kind == "P":
            v, m = ev(row), mag(row)
            st[2] += 1
            st[1] += abs(claim) > 1e-12
            st[3] = max(st[3], abs(claim))
            st[4] = max(st[4], abs(v - claim) / (1 + m))
            st[5] = min(st[5], v / (1e-300 + m) if m > 1e-13 else 0)
        else:
            M = np.array([[ev(y) for y in r] for r in row])
            assert M.shape == np.shape(claim), (f, l, M.shape, np.shape(claim))
            m = max(mag(y) for r in row for y in r)
            st[2] += M.size
            st[1] += np.abs(claim).max() > 1e-12
            st[3] = max(st[3], np.abs(claim).max())
            st[4] = max(st[4], np.abs(M - claim).max() / (1 + m))
            if positive:
                st[5] = min(st[5], np.linalg.eigvalsh((M + M.T) / 2)[0] / m if m > 1e-13 else 0)
    if verbose:
        print(cfg.name, cfg.sizes(), "profiles", len(V.pairs), "seconds", round(time.time() - t0, 1))
        for k in sorted(stats):
            a = stats[k]
            print(f"  {k[0]:22s}{k[1]:4d} {k[2]} rows {a[0]:5d} nonzero {a[1]:5d} entries {a[2]:7d} max {a[3]:10.3g} dev {a[4]:8.1e}"
                  + (f"  min {a[5]:9.2e}" if positive and k[2] != "E" else ""))
    return stats


if __name__ == "__main__":
    from config import formal, random_graph

    seed = int(sys.argv[1])
    g = random_graph((10, 10, 11), 3, 5, seed, tries=20000)
    st = run(formal(*g, seed))
    bad = [k for k, a in st.items() if a[4] > 1e-9]
    print("deviations:", bad)
