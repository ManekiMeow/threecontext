"""A far pair covering one side and missing eight on the other. See FAR_SHARP.md."""

from itertools import product

from control import h33, psd_rank


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    sizes, raw = h33()
    assert sizes == (9, 12, 12) and psd_rank(raw) == 20

    # In a direct sum of two identical copies, keep the copies separate
    # on point 0, on every B-line and on C-lines incident with point 0.
    def tags(j):
        if j == 0 or 9 <= j < 21 or (j >= 21 and raw[j][0]):
            return [(0,), (1,)]
        return [(0, 1)]

    events = [(j, set(bits)) for j in range(33) for bits in tags(j)]
    g = [[raw[i][j] * len(s & t) for j, t in events] for i, s in events]
    A, B, C = range(10), range(10, 34), range(34, 50)
    assert len(g) == 50
    for side in A, B, C:
        assert sum(g[i][i] for i in side) == 144
        assert all(g[i][j] == 0 for i in side for j in side if i != j)
        for i in range(50):
            assert sum(g[i][j] for j in side) == g[i][i] > 0
    assert 9 * (g[0][0] + g[1][1]) == 144
    reach = [{j for j in range(50) if i != j and g[i][j]} for i in range(50)]
    for j in B:
        line, bits = events[j]
        if not raw[line][0]:
            other = 1 - next(iter(bits))
            assert not g[j][other]
            reach[j].add(other)
            reach[other].add(j)
    assert all(
        not (j in reach[i] and k in reach[i] and k in reach[j])
        for i, j, k in product(A, B, C)
    )
    assert reach[0].isdisjoint(reach[1])
    missed = [set(side) - reach[0] - reach[1] for side in (B, C)]
    assert list(map(len, missed)) == [0, 8]
    assert sum(g[i][i] for i in missed[1]) == 96
    print("10,24,16 rank", psd_rank(g), "combined probability 1/9, misses 0 and 8")


if __name__ == "__main__":
    main()
