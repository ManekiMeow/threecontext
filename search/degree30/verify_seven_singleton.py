"""No singleton in the presence of a (7,2) event."""

from pathlib import Path
import gzip
import json

from model import System
from verify import verify
from verify_seven_leaf import Local

CONTACTS = ((), (3,), (4,), (3, 5))
N = 8


class Singleton(Local):
    # x,b,d,u,v,w,y,z. The contexts are C, A, B in this order.
    fixed = ((0,), (3, 4, 5, 6), (1, 2, 7))
    contexts = (0, 2, 2, 1, 1, 1, 1, 2)
    closed = Local.closed | {(6, 2)}
    mass_caps = {0: (1, 2), 6: (9, 25)}
    swap = ()
    all_blocks = True

    def __init__(self, contact):
        System.__init__(self)
        self.contact = contact
        self.edges = {(0, 1), (0, 2), (1, 3), (1, 4), (2, 4), (2, 5), (0, 6), (6, 7)} | {
            (j, 7) for j in contact
        }
        self.base = [()] + [(i,) for i in range(N)]
        self.base.extend((i, -1 - c) for i in range(N) for c in range(3) if self.contexts[i] != c)
        for i, j in sorted(self.edges):
            self.base.extend([(i, j), (j, i)])
        self.g = self.gram(None, ())
        for c in range(3):
            self.extend(c)
        self.eq = [f for f in self.eq if any(f.values())]

    def patterns(self, c):
        if c == 1:
            yield (0,)
            yield (0, 7)
        if c == 2:
            yield from [(), (3,), (4,), (5,), (3, 5)]
        if c == 0:
            for p in [(1, 2), (1, 5), (2, 3), (4,), (3, 5), (3, 4), (4, 5), (3, 4, 5)]:
                yield p + (6,)
                if not set(self.contact).intersection(p):
                    yield p + (7,)


if __name__ == "__main__":
    with gzip.open(Path(__file__).with_name("seven_singleton.json.gz"), "rt") as stream:
        data = json.load(stream)
    for contact, cert in zip(CONTACTS, data, strict=True):
        print(contact)
        verify(Singleton(contact), cert)
