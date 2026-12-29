"""Re-use the 22 path model, changing only the unlisted-column bounds."""

import gzip
import json
from pathlib import Path

from rowcaps import total

# isort: split
# The preceding import adds search/degree30 to the module path.
from verify import verify
from verify_two_paths import CODE, ZERO, Paths, U, col, equations

FILE = Path(__file__).with_name("two11.json.gz")


class Paths11(Paths):
    def local(self, mask):
        names, eqs, bounds, _ = equations(CODE, mask, 1)

        def entry(tag):
            return self.var("g", mask, tag) if tag is not None else ZERO

        g = [[entry(tag) for tag in line] for line in names]
        self.blocks.append(g)
        self.eq.extend(total(v * entry(k) for k, v in eq.items()) for eq in eqs)
        self.pos.extend(total(-v * entry(k) for k, v in b.items()) for b in bounds[:12])
        state, z = entry("state"), entry("zm")
        mass = total(g[0][col(j)] for j in U)
        self.pos.extend(
            [5 * state - 9 * z, 9 * z - max(0, 1 - mask.bit_count()) * state, state - z - mass]
        )
        self.pos.append(
            12 * mass
            - 4 * state
            - 8 * total(g[col(j) + 1][col(k) + 2] for j in U for k in U if j != k)
        )
        return g


def generate():
    from generate_projections import generate as certify

    cert = certify(Paths11(), verify)
    FILE.write_bytes(gzip.compress(json.dumps(cert, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    verify(Paths11(), json.loads(gzip.decompress(FILE.read_bytes())))
