"""E5 / E6.  joint_counts.conditional and .apply are run on stub views whose pairs are the 2420 types of the case XYZ (and 611 of case 34);
every frequency r_p is a free symbol.  For a root of given degrees the frequencies satisfy r_p >= 0 and
   sum_{A partners} r_p = sum_{B partners} r_p = sum_{C partners} r_p = root .
A row  sum c_p r_p >= 0  therefore follows from these relations alone  iff  min_A c + min_B c + min_C c >= 0
(LP duality on a product of three simplices; the same for the rows weighted with 10 p_i).  Such rows are called trivial."""
import sys
from collections import Counter, defaultdict
from itertools import permutations
R = "../../../unequal"
sys.path.insert(0, R)
sys.dont_write_bytecode = True
import joint_five, joint_counts
from joint_catalog import marks
from unequal import Form, total

SHAPE = (10, 10, 11)


class P:
    def __init__(self, rec, tab):
        self.o, self.dest, self.edges, self.counts = rec
        self.edges = ((0, 1),) if self.edges else ()
        self.deg = [d for _, d in marks(rec)]
        self.r = Form({tab.setdefault(("r", rec), len(tab) + 1): 1})
        self.g = defaultdict(dict)
        for i in (1, 2):
            self.g[i][i] = Form({tab.setdefault(("t", i, rec), len(tab) + 1): 1})
        self.g[1][2] = self.g[2][1] = Form({tab.setdefault(("s", rec), len(tab) + 1): 1})

    def degree(self, i=0):
        return self.deg[i]


class V:
    def __init__(self, o, recs, tab):
        self.context_sizes = o
        self.p = [P(r, tab) for r in sorted(recs) if r[0] == o]

    def rows(self, dest, d=None):
        return [p for p in self.p if p.dest == dest and (d is None or p.degree() == d)]


class S:
    pass


CODE = open(R + "/joint_counts.py").read().split("\n")


def run(case):
    recs = joint_five.records(case)
    same = [r for r in recs if r[1] == 0 and r[0][0] == 10]
    print(case, "types", len(recs), " two events of a ten with b-5 common neighbours in B:",
          sum(r[3][1][2] == r[0][1] - 5 for r in same), " most common neighbours, by b:",
          {b: max(r[3][1][2] for r in same if r[0][1] == b) for b in (10, 11)})
    os_ = [r for r in same if joint_counts.one_step(P(r, {}))]
    print("   one-step types (first target, second target private counts):", len(os_), "of", len(same),
          " with one target:", sum(joint_counts.one_step(P(r, {})) == 1 for r in os_), " both:", sum(joint_counts.one_step(P(r, {})) == 2 for r in os_))
    tab = {}
    s = S(); s.one = Form({0: 1}); s.views = {o: V(o, recs, tab) for o in set(permutations(SHAPE))}
    back = {v: k for k, v in tab.items()}
    seen = defaultdict(Counter)
    for o, v in sorted(s.views.items()):
        for d in sorted({p.degree() for p in v.rows(0)}):
            # record from which source line each row comes
            class L(list):
                def append(self, x):
                    f = sys._getframe(1)
                    list.append(self, (f.f_lineno, x))
                def extend(self, xs):
                    f = sys._getframe(1)
                    for x in xs:
                        list.append(self, (f.f_lineno, x))
            s.pos = L()
            joint_counts.conditional(s, v, d, True)
            order_c = (o[0], o[2], o[1])
            grp = {"A": {("r", (p.o, p.dest, bool(p.edges), p.counts)) for p in v.rows(0, d)},
                   "B": {("r", (p.o, p.dest, bool(p.edges), p.counts)) for p in v.rows(1, d)},
                   "C": {("r", (p.o, p.dest, bool(p.edges), p.counts)) for p in s.views[order_c].rows(1, d[::-1])}}
            for line, row in s.pos:
                row = {back[k] if k else "one": c for k, c in row.items() if c}
                kind = {k[0] if k != "one" else k for k in row}
                if not row:
                    seen[line]["zero row"] += 1; continue
                if kind == {"r"} or kind == {"t"} and all(k[1] == 1 for k in row):
                    c = {("r", k[-1]): x for k, x in row.items()}
                    assert all(any(k in g for g in grp.values()) for k in c)
                    m = sum(min(c.get(k, 0) for k in g) for g in grp.values())
                    seen[line]["trivial" if m >= 0 else "not trivial"] += 1
                else:
                    seen[line]["other quantities"] += 1
    for line in sorted(seen):
        print(f"   {line:4d} {dict(seen[line])}   {CODE[line-1].strip()[:110]}")


for case in ("34", "XYZ"):
    run(case)
