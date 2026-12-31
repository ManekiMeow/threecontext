"""Exact finite checks for Section 4 of phase_gluing.md, Python 3.10+."""

from math import isqrt


def indices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def check_family(sets):
    """Mark a star, then close triangles with nonempty triple intersection."""
    size = len(sets)
    edges = [sum(1 << j for j, t in enumerate(sets) if s & t) for s in sets]
    hub = edges.index((1 << size) - 1)
    marked = [(1 << hub) | (1 << i) for i in range(size)]
    marked[hub] = edges[hub]
    rounds = 0
    while marked != edges:
        progress = False
        for i, s in enumerate(sets):
            for j in indices(edges[i] & ~marked[i] & ((1 << i) - 1)):
                pair = s & sets[j]
                if any(pair & sets[k] for k in indices(marked[i] & marked[j])):
                    marked[i] |= 1 << j
                    marked[j] |= 1 << i
                    progress = True
        if not progress:
            raise ValueError("unmarked intersection edges remain")
        rounds += 1
    return rounds


def check(p):
    if any(p % k == 0 for k in range(2, isqrt(p) + 1)):
        raise ValueError("expected prime modulus")
    powers = {pow(x, 6, p) for x in range(1, p)}
    if p - 1 not in powers or 6 * len(powers) != p - 1:
        raise ValueError("expected symmetric subgroup of index six")
    reps = []
    left = set(range(p))
    while left:
        x = min(left)
        reps.append(x)
        left -= {x * h % p for h in powers}

    root = powers | {0}
    closed = [sum(1 << ((u + x) % p) for u in root) for x in range(p)]
    anchor = [closed[0] & s for s in closed]
    m = min(anchor[u].bit_count() for u in reps)
    b = max(sum(not (anchor[u] & t) for t in anchor) for u in reps)
    if m <= max(2, 2 * b):
        raise ValueError("insufficient open or connected common neighbourhoods")
    rounds = {x: check_family([anchor[u] for u in indices(closed[x])])
              for x in reps if x not in root}
    print(f"p={p}  m={m}  b={b}  closure rounds by representative {rounds}")


if __name__ == "__main__":
    for modulus in (1801, 1933, 2089, 2281, 2341, 3457):
        check(modulus)
