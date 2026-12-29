"""Pair types of actual maximal triangle-free graphs (graphs_<case>.txt) against joint_five.records(case).

Each graph is checked from scratch: 3-partite, triangle-free, maximal, degrees 3..5, families of the case, different
lists, strict expansion of every zero rectangle (union of two lists) x (common list).  Then the type of every
ordered pair for every physical order is read off the graph and looked up in the audited catalogue.
"""
import sys
from collections import Counter
from itertools import permutations
import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
W = "."
sys.path.insert(0, R)

CTX = (tuple(range(10)), tuple(range(10, 20)), tuple(range(20, 31)))


def read(line):
    w = line.split()
    v = list(map(int, w[4:]))
    N = [set() for _ in range(31)]

    def link(i, j):
        N[i].add(j)
        N[j].add(i)

    for a in range(10):
        for b in range(10):
            if v[a] >> b & 1:
                link(a, 10 + b)
        for c in range(11):
            if v[10 + a] >> c & 1:
                link(a, 20 + c)
    for b in range(10):
        for c in range(11):
            if v[20 + b] >> c & 1:
                link(10 + b, 20 + c)
    return w[0], N


def context(i):
    return 0 if i < 10 else 1 if i < 20 else 2


def valid(case, N):
    fams = {"X": 0, "Y": 0, "Z": 0}
    for i in range(31):
        s = context(i)
        fives = set()
        for t in range(3):
            if t == s:
                assert not N[i] & set(CTX[t])
                continue
            d = len(N[i] & set(CTX[t]))
            assert 3 <= d <= 5
            if d == 5:
                f = "X" if s == 2 else "Y" if t == 2 else "Z"
                fives.add(f)
                assert f in case, (case, f)
        if s == 2:
            assert sum(len(N[i] & set(CTX[t])) for t in (0, 1)) <= 9
        if case.endswith("55") and s != 2:
            assert fives in (set(), {"Y", "Z"})
        for f in fives:
            fams[f] += 1
        for j in range(31):
            if context(j) == s:
                if i < j:
                    for t in range(3):
                        if t != s:
                            T, U = set(CTX[t]), set(CTX[3 - s - t])
                            assert (N[i] ^ N[j]) & T
                            h = len(N[i] & N[j] & T)
                            u = len((N[i] | N[j]) & U)
                            assert not h or len(T) - h + len(U) - u >= 11
            else:
                assert (j in N[i]) == (not N[i] & N[j])
    if case != "34":
        assert all(fams[f] for f in case.removesuffix("55"))


def pair_types(N):
    out = Counter()
    for order in permutations(CTX):
        o = tuple(map(len, order))
        for i in order[0]:
            for dest in (0, 1):
                for j in order[dest]:
                    if i == j:
                        continue
                    cells = tuple((sum(1 for y in c if y not in (i, j) and y in N[i] and y not in N[j]),
                                   sum(1 for y in c if y not in (i, j) and y not in N[i] and y in N[j]),
                                   sum(1 for y in c if y not in (i, j) and y in N[i] and y in N[j]))
                                  for c in order)
                    out[o, dest, j in N[i], cells] += 1
    return out


if __name__ == "__main__":
    import joint_five
    cases = sys.argv[1:] or ["34", "X", "Y", "Z", "XY", "XZ", "YZ", "XYZ", "YZ55", "XYZ55"]
    for case in cases:
        rec = joint_five.records(case)
        seen, n, bad = set(), 0, Counter()
        for line in open(f"{W}/graphs_{case}.txt"):
            c, N = read(line)
            assert c == case
            valid(case, N)
            t = pair_types(N)
            for k in t:
                if k not in rec:
                    bad[k] += 1
            seen |= set(t)
            n += 1
        print(case, "graphs", n, "types seen", len(seen & rec), "of", len(rec), "types outside the catalogue", len(bad), flush=True)
        for k in list(bad)[:5]:
            print("   ", k)
