"""Check the principal-cosine moment bounds on H33 and two asymmetric splits."""

from control import asymmetric_h33, h33, refined_h33
from control_full import instance
from control_joint import verify
from joint_angles import localize, lower_atom, moments, dispersion


def check(sizes, gram):
    _, s, values = instance(sizes, gram)
    values = {i: 64 * x for i, x in values.items()}
    old = len(s.ids)

    def evaluate(row):
        return sum(values[j] * x for j, x in row.items())

    # Each split adds a direction orthogonal to the other two contexts.
    # Eight squared cosines remain 1/4 on the point-line pair, the rest zero.
    assert sorted(sizes) == list(sizes)
    for o in sorted(s.views):
        if o[0] != sizes[0]:
            continue
        n = len(s.ids)
        m = moments(s, o)
        assert evaluate(m[0]) == (o[0] - 1) * values[0]
        for j in (1, 2, 3):
            assert 4**j * evaluate(m[j]) == 8 * values[0]
        assert evaluate(dispersion(s, o)) == (o[0] - 9) * values[0]
        localize(s, o[:2], 1, 4)
        assert len(s.ids) == n
        lower_atom(s, o, 1, 4)
        for i in (1, 2, 3):
            values[s.ids["principal", o, i]] = values[0] // 4**i
    assert len(s.ids) > old
    verify(s, values)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
