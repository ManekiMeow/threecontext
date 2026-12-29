"""Build the author's model with a recorder: every row and block remembers its source line
and a snapshot of the simple local variables of the frame that produced it.
Nothing of the author's code is changed; only the lists that store rows are replaced."""
import os, sys
from fractions import Fraction

import os; R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../../..")
UN = R + "/unequal"
sys.dont_write_bytecode = True
if UN not in sys.path:
    sys.path.insert(0, UN)

import unequal            # noqa: E402  (installs the degree30 path)
import projections        # noqa: E402

META = {}      # id(row or block) -> (file, line, function, locals snapshot)
KEEP = []      # keep every object alive so that ids stay unique
SKIP = {"arrow"}


def simple(x):
    if isinstance(x, (int, str, bool, Fraction, type(None))):
        return True
    return isinstance(x, tuple) and all(simple(y) for y in x)


def snap(fr):
    out = {}
    for k, v in fr.f_locals.items():
        if simple(v):
            out[k] = v
        elif isinstance(v, projections.Pair):
            out[k] = ("PAIR", v.colours, v.edges, v.counts)
        elif isinstance(v, unequal.View):
            out[k] = ("VIEW", v.context_sizes)
        elif isinstance(v, list) and len(v) < 500 and v and all(simple(y) for y in v):
            out[k] = tuple(v)
        elif isinstance(v, dict) and not isinstance(v, unequal.Form) and len(v) < 500 and all(simple(y) for y in v):
            out[k] = ("KEYS", tuple(v))
            if v and all(isinstance(y, (list, tuple)) and all(simple(z) for z in y) for y in v.values()):
                out[k + "*"] = {a: tuple(b) for a, b in v.items()}
    return out


def note(obj, depth=2, idx=0):
    fr = sys._getframe(depth)
    while fr.f_code.co_name in SKIP or fr.f_code.co_filename.startswith("<"):
        fr = fr.f_back
    chain = []
    g = fr
    for _ in range(4):
        if g is None:
            break
        chain.append((os.path.basename(g.f_code.co_filename), g.f_lineno, g.f_code.co_name))
        g = g.f_back
    up = None
    if fr.f_code.co_name in ("mass", "block"):
        g = fr.f_back
        up = (os.path.basename(g.f_code.co_filename), g.f_lineno, g.f_code.co_qualname, snap(g))
    META[id(obj)] = (os.path.basename(fr.f_code.co_filename), fr.f_lineno,
                     fr.f_code.co_qualname, snap(fr), tuple(chain), idx, up)
    KEEP.append(obj)


class Rec(list):
    def append(self, x):
        note(x)
        super().append(x)

    def extend(self, xs):
        xs = list(xs)
        for i, x in enumerate(xs):
            note(x, 2, i)
        super().extend(xs)

    def __iadd__(self, xs):
        xs = list(xs)
        for x in xs:
            note(x)
        super().extend(xs)
        return self

    def __setitem__(self, i, x):
        note(x)
        super().__setitem__(i, x)


_init = unequal.System.__init__


def init(self):
    self.ids = {}
    self.eq, self.pos, self.blocks = Rec(), Rec(), Rec()
    self.one = self.moment((), ())


unequal.System.__init__ = init


def dedup(self):
    """As in unequal.Bank.dedup, but the surviving row keeps the source of the last writer
    and remembers all sources."""
    from math import gcd
    for kind in ["eq", "pos"]:
        out = {}
        for row in getattr(self, kind):
            pairs = sorted((i, x) for i, x in row.items() if x)
            if pairs:
                den = gcd(*(x for _, x in pairs))
                if pairs[0][1] < 0 and kind == "eq":
                    den = -den
                sig = tuple((i, x // den) for i, x in pairs)
                new = unequal.Form(sig)
                m = META.get(id(row))
                old = out.get(sig)
                META[id(new)] = m
                KEEP.append(new)
                out[sig] = new
        lst = Rec()
        list.extend(lst, out.values())
        setattr(self, kind, lst)


unequal.Bank.dedup_original = unequal.Bank.dedup


def nodedup(self):
    pass


def source(row):
    return META[id(row)]
