"""Linear identities and localizers for individual principal cosines."""

from joint_spectral import word, root, degrees
from unequal import total


def trace(s, o, w):
    """Real state-reduced trace of A w in order o."""
    return o[0] * total(word(s, o, d, w) for d in degrees(s.views[o])) - s.one


def moments(s, o):
    """Sum of powers of the squared cosines between the first two reduced contexts."""
    return [(min(o[:2]) - 1) * s.one] + [trace(s, o, ("ba" * j)[:-1]) for j in (1, 2, 3)]


def dispersion(s, o):
    """16 times the squared deviations from 1/4."""
    n, e, f, _ = moments(s, o)
    return 16 * f - 8 * e + n


def localize(s, pair, top, den):
    """Assume every indicated pair has largest squared cosine at most top/den."""
    if not 0 <= top <= den or den <= 0:
        raise ValueError("Invalid cosine bound")
    a, b = pair
    sizes = list(s.context_sizes)
    sizes.remove(a)
    sizes.remove(b)
    (c,) = sizes
    m = moments(s, (a, b, c))
    entries = [top * x - den * y for x, y in zip(m, m[1:])]
    s.blocks.append([[entries[i + j] for i in range(2)] for j in range(2)])
    for x, y in sorted({(a, b), (b, a)}):
        # Put the two tested projections in positions AB, BA or BC.
        for o, u, v in (((x, y, c), "a", "b"), ((y, x, c), "b", "a"), ((c, x, y), "b", "c")):
            for d in degrees(s.views[o]):
                t = root(s, o, d, "t")

                def entry(i, j):
                    z = word(s, o, d, i + u + j)
                    w = word(s, o, d, i + u + v + u + j)
                    return (10 * top) * z - (10 * den) * w + (den - top) * t

                basis = [""] + [w for w in "bc" if w != u]
                s.blocks.append([[entry(i, j) for j in basis] for i in basis])


def lower_atom(s, o, bottom, den):
    """Assume at least one squared cosine is >= bottom/den for this pair in every order."""
    if not 0 <= bottom <= den or den <= 0:
        raise ValueError("Invalid lower bound")
    n, e, f, g = moments(s, o)
    # Subtract a single atom, with a variable location. Retain all four moments
    # of the other atoms. The last two variables model its square and cube.
    u, v, w = [s.var("principal", o, i) for i in (1, 2, 3)]

    def test(x, y, z, t, lo, hi):
        s.blocks.append([[hi * y - lo * x, hi * z - lo * y], [hi * z - lo * y, hi * t - lo * z]])
        s.blocks.append([[x - y, y - z], [y - z, z - t]])

    test(s.one, u, v, w, bottom, den)
    test(n - s.one, e - u, f - v, g - w, 0, 1)


def apply(s, *, low=False):
    """Two tens with a third size different from ten. Optional low event between them."""
    if s.context_sizes.count(10) != 2:
        raise ValueError("Requires two tens")
    (c,) = [k for k in s.context_sizes if k != 10]
    o = 10, 10, c
    q = s.spectral_traces[0]
    _, e, f, _ = moments(s, o)
    d = e - 4 * s.one + 4 * trace(s, o, "cbc")
    x2 = q - 6 * s.one - 2 * e
    s.pos.extend(
        [
            14 * s.one - 4 * f - x2,
            29 * (22 * s.one - q) - 24 * d,
            72 * d - s.one,
            1649 * s.one - 75 * q,
        ]
    )
    if low:
        s.pos.extend([400 * d - 17 * s.one, 549 * s.one - 25 * q, 200 * q - 3617 * s.one])
