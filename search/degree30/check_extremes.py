"""Small rational checks of the common spectral range in note 141."""
from fractions import Fraction as F

from extremes import bounds

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

# Polynomial identities by interpolation, degrees at most 7 and 3.
for d in map(F, range(9)):
    w = 2+d/2-5*d**2/16-3*d**3/64
    assert (2-d)*w**2+4*d**2-8 == d**4*(2464+32*d-102*d*d-9*d**3)/4096
    w = 2+d/2-7*d**2/24
    assert (2-d)*w**2+4*d**2-8 == d**2*(96+192*d+266*d*d-49*d**3)/576
    for v in map(F, range(5)):
        u = v+d
        assert v**2*(3+v)+u**2*(3-u)+3*d*d/2+d**3/4 == 3*(2-d)*(u+v)**2/4+3*d*d

assert 192**2 < 4*96*266
b = F(10985, 10000)
assert 4*b*b + 8*b**3/9 > 6 and 3*b + 7*b*b/12 < 4
assert bounds((1, 1)) == (1, 1)
assert bounds((F(3, 2), F(3, 2))) == (F(1, 2), F(3, 2))
for a in [F(3, 4), F(9, 10), F(6, 5), F(7, 5)]:
    c, _ = bounds((a, F(3, 2)))
    assert c == F(11, 10) or (2-a+c)*(a+c)**2 + 4*(a-c)**2 >= 8
print("Common spectral bound and endpoint checks passed")


def windows():
    from model import System
    from extremes import overlap
    from pathlib import Path

    for x, a, b, c in [
        ("20", 0, 1, 1),
        ("20.10", F(".75"), F("1.252"), F(".913")),
        ("20.25", F("1.5"), F("1.5"), F(".82")),
    ]:
        s = System()
        assert overlap(s, (x, x)) == ((a, b), c)
        assert all(type(k) is int for row in s.pos for k in row.values())
    # Verify both comparisons on every box specified in the note.
    p = Path(__file__).resolve().parents[2] / "exclusions" / "141-sign-range.md"
    lines = p.read_text().split("|---|---:|---:|---:|---:|")[1].strip().splitlines()[:4]
    for line in lines:
        v6, v7, u6, u7 = map(F, line.split("|")[2:6])
        assert min(v7 - v6, u7 - u6) > F(1, 100)
    print("Q windows and all four diagnostic boxes checked")


windows()
