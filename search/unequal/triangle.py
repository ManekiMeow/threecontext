import gzip
import json
from pathlib import Path

from rowcaps import Form, System, total, verify

# isort: split
# The preceding import adds search/degree30 to the module path.
from verify_degree_two_star import local

FILE = Path(__file__).with_name("triangle.json.gz")


def triangle(mask):
    s = System()
    initial = (3, 5, 6)
    names, eqs, rhs = local(((mask,), (), False), initial)

    def val(x):
        if x is None:
            return Form()
        if x == "state":
            return s.one
        return s.var(x)

    def form(c):
        return total(w * val(x) for x, w in c.items())

    s.eq.extend(form(c) for c in eqs)
    s.pos.append(-1 * form(rhs))
    s.blocks.append([[val(x) for x in line] for line in names])
    return s


def generate():
    from generate import round_dual, solve

    certs = []
    for m in (1, 3, 7):
        s = triangle(m)
        cert = round_dual(s, solve(s))
        verify(s, cert)
        certs.append(cert)
    FILE.write_bytes(gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    for m, cert in zip((1, 3, 7), json.loads(gzip.decompress(FILE.read_bytes())), strict=True):
        verify(triangle(m), cert)
        print("Triangle with external mask", m, "excluded")
