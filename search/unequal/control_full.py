"""Exercise all compatible joint constraints together on three integer examples."""

from math import lcm
import joint_refine
import joint_population
import joint_covariance
import joint_strength
from joint import build, extend
from control import asymmetric_h33, assignment, h33, observe, refined_h33, second_projections
from control_joint import assignment_joint_density, verify
from control_swapped import direct
from control_spectral import spectral_values
from control_incidence import assignment_incidence


def instance(sizes, gram):
    named, orders, records = observe(sizes, gram)
    data = named.data
    s = build(sizes, records, twice=True, star=True)
    matrices = second_projections(data, orders, s)
    values, _ = assignment(named, orders, s, matrices)
    values = {i: x * data.G[-1][-1] ** 2 for i, x in values.items()}
    extend(s, 1, max(sizes), minimal=False)
    joint_refine.apply(s)
    joint_population.apply(s)
    joint_covariance.apply(s)
    joint_strength.apply(s)
    assignment_joint_density(s, data, values)
    values.update(spectral_values(named, orders, s, values[0]))
    assignment_incidence(s, data, values)
    table = direct(data, orders)
    for key, i in s.ids.items():
        if key in table:
            z = values[0] * table[key]
            assert values.setdefault(i, z) == z
    den = lcm(*(x.denominator for x in values.values()))
    exact = {i: int(den * x) for i, x in values.items()}
    assert all(den * x == exact[i] and abs(x) <= 10 * values[0] for i, x in values.items())
    return data, s, exact


def check(sizes, gram):
    _, s, exact = instance(sizes, gram)
    verify(s, exact)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    for case in h33, asymmetric_h33, refined_h33:
        check(*case())
