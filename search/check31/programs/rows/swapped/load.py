"""Build the part of the joint model that contains the audited rows and keep the source line of each row.

make(records, shape) -> (bank, log)   log = list of (kind, file, line, args, row)   kind in E P G
Only the modules needed for the coordinates of the three audited files are applied.
"""
import os
import sys
import time

import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../../unequal")
sys.dont_write_bytecode = True
sys.path.insert(0, R)
sys.path.insert(1, os.path.join(os.path.dirname(R), "degree30"))

import unequal  # noqa: E402

AUDITED = ("joint_swapped.py", "joint_incidence.py", "tt_high_residual.py")


class Log(list):
    """A list that remembers for each element the file and line of the statement that appended it."""

    def __init__(self, kind, rows=()):
        super().__init__(rows)
        self.kind = kind
        self.src = [("", 0, {}, 0)] * len(self)

    KEEP = ("o", "d", "e", "key", "dest", "m", "n", "x", "y", "cross", "sign", "z", "p", "label", "outside", "i", "j",
            "k", "keys", "rev", "h", "complement", "left", "right", "common", "private", "groups", "names", "l", "f", "eps",
            "b", "a", "c", "other", "samples", "den")

    @classmethod
    def where(cls):
        f = sys._getframe(2)
        while f.f_code.co_name.startswith("<"):
            f = f.f_back
        name = os.path.basename(f.f_code.co_filename)
        loc = {}
        if name in AUDITED:
            fl = f.f_locals
            for k in cls.KEEP:
                if k in fl:
                    v = fl[k]
                    if k in ("common", "private"):
                        v = list(v)
                    elif k == "groups":
                        v = {u: list(w) for u, w in v.items()} if isinstance(v, dict) else None
                    elif k in ("i", "j", "x", "y", "z", "l", "h", "k", "f") and not isinstance(v, (int, str, tuple)):
                        v = None
                    loc[k] = v
        return name, f.f_lineno, loc

    def append(self, x):
        self.src.append((*self.where(), 0))
        super().append(x)

    def extend(self, xs):
        n = len(self)
        super().extend(xs)
        w = self.where()
        self.src.extend([(*w, k) for k in range(len(self) - n)])

    def __delitem__(self, i):
        del self.src[i]
        super().__delitem__(i)


def make(records, shape=(10, 10, 11), complement=True, quiet=True):
    import joint_density
    import joint_incidence
    import joint_spectral
    import joint_swapped
    import tt_high_residual

    t0 = time.time()
    s = unequal.build(shape, records, twice=True, star=True)
    for k in ("eq", "pos", "blocks"):
        setattr(s, k, Log({"eq": "E", "pos": "P", "blocks": "G"}[k], getattr(s, k)))
    for v in s.views.values():
        v.eq, v.pos, v.blocks = s.eq, s.pos, s.blocks
    base = {k: len(getattr(s, k)) for k in ("eq", "pos", "blocks")}
    joint_density.apply(s)
    joint_spectral.apply(s)
    marks = [dict((k, len(getattr(s, k))) for k in base)]
    joint_swapped.apply(s)
    marks.append(dict((k, len(getattr(s, k))) for k in base))
    joint_incidence.apply(s)
    marks.append(dict((k, len(getattr(s, k))) for k in base))
    tt_high_residual.apply(s, complement=complement)
    marks.append(dict((k, len(getattr(s, k))) for k in base))
    s.base, s.marks = base, marks
    if not quiet:
        print("built in", round(time.time() - t0, 1), "s; ids", len(s.ids), {k: len(getattr(s, k)) for k in base})
    return s


def audited(s, full=False):
    """(kind, file, line, row) of all rows appended by the audited files, in order of appearance per kind."""
    for k, kind in (("eq", "E"), ("pos", "P"), ("blocks", "G")):
        rows = getattr(s, k)
        for src, row in zip(rows.src, rows):
            if src[0] in AUDITED:
                yield (kind, src[0], src[1], row, src[2], src[3]) if full else (kind, src[0], src[1], row)


if __name__ == "__main__":
    from collections import Counter

    import joint_five

    case = sys.argv[1] if len(sys.argv) > 1 else "34"
    rec = joint_five.records(case)
    print(case, "profiles", len(rec))
    s = make(rec, quiet=False)
    c = Counter((f, l, k) for k, f, l, _ in audited(s))
    for key in sorted(c):
        print(*key, c[key])
