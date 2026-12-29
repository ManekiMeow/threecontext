"""Direct integer proof of Theorem 3.93j, independent of the local exclusions."""
import gzip
import json
from math import comb
from pathlib import Path

from model import Form
from projections import Projected
from verify_wide import verify

DEGREES = [(a, b) for a in range(3, 7) for b in range(3, 7) if a+b <= 10]
FILE = Path(__file__).with_name('minimum.json.gz')


class Minimum(Projected):
    def profile(self, c, edges, counts):
        if c[1] == 0:
            # Each common neighbour in one context must see a distinct
            # subset of the complement of both roots' neighbourhoods in the other.
            for a, b in ((1, 2), (2, 1)):
                unused = 10 - sum(counts[a])
                if counts[b][2] > sum(comb(unused, k) for k in range(3, unused+1)):
                    return Form(), [[Form() for _ in range(3)] for _ in range(3)], []
        return super().profile(c, edges, counts)

    def split(self, vals, keys, label):
        dest, counts = label
        if dest == 1:
            # A common C-neighbour of i in A and j in B cannot see any
            # B-neighbour of i. The roots are nonadjacent in these profiles.
            keys = [k for k in keys if k <= 10-counts[1][0]]
        yield from super().split(vals, keys, label)

    def grouped(self, d):
        super().grouped(d)
        # Keep principal submatrices. Omit the state and, for same-context
        # partners, the final singleton column duplicating the first root.
        for i in (-2, -1):
            block = self.blocks[i]
            end = len(block) - int(i == -2)
            self.blocks[i] = [row[1:end] for row in block[1:end]]


def problem():
    system = Minimum()
    system.build(DEGREES)
    return system


if __name__ == '__main__':
    verify(problem(), json.loads(gzip.decompress(FILE.read_bytes())))
