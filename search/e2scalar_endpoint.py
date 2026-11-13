"""Exact arithmetic checks for Lemma 78's scalar-defect endpoint obstruction.

The proof is analytic (RESULTS.md, Section 2.5). These checks validate its
polynomial identities, rational constants, counting contradiction and the
remaining necessary degree-profile count; they are not a support search.
"""
from fractions import Fraction as F
import itertools
import json
from pathlib import Path


def multiply(p, q):
    out = [F(0)]*(len(p)+len(q)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(q): out[i+j] += a*b
    return out


def verify():
    # a(7/9-a)^2 - 4/81 = (a-1/9)(a-4/9)(a-1).
    lhs = [-F(4,81), F(49,81), -F(14,9), F(1)]
    rhs = multiply(multiply([-F(1,9),F(1)],[-F(4,9),F(1)]),[-F(1),F(1)])
    assert lhs == rhs
    # A one-dimensional involution block has sum +/-1 or +/-3, never +/-1/3.
    sums = {sum(signs) for signs in itertools.product((-1,1),repeat=3)}
    assert all(F(x*x) != F(1,9) for x in sums)
    assert 1+2*(10-1) == 19
    row_cap = F(1,10)+F(9,10)*F(4,9)
    off_diagonal = (1-F(4,9))/10
    assert row_cap == F(1,2) and off_diagonal == F(1,18)
    assert 2*(4-1) == 6 < 9
    catalog = json.loads((Path(__file__).parent/'uniform30_pilot/degree_profiles.json').read_text())
    no_degree_two, cubic, remaining = [], [], []
    for index,triple in enumerate(catalog['profiles']):
        if any(p[0] or p[3] for p in triple): continue
        no_degree_two.append(index)
        has_cubic = False
        for k,l in itertools.combinations(range(3),2):
            first = [j for j in range(3) if j != k].index(l)
            second = [j for j in range(3) if j != l].index(k)
            has_cubic |= all(n == 0 or t[first] == 3 for n,t in zip(triple[k],catalog['types'])) and all(
                n == 0 or t[second] == 3 for n,t in zip(triple[l],catalog['types']))
        (cubic if has_cubic else remaining).append(index)
    assert (len(no_degree_two),len(cubic),len(remaining)) == (476,66,410)
    return {'scope':'thirty-event GHZ realizations with E squared scalar on the reduced event span',
            'profile_reduction_stage':'Lemma 78 and Theorem 77; Theorem 79 further reduces this to 55',
            'forced_dimension':19, 'allowed_degree_types':[[3,3],[3,4],[4,3],[4,4]],
            'pair_squared_singular_value_interval':['1/9','4/9'],
            'degree_two_row_norm_squared':str(row_cap),
            'forced_off_diagonal_Gram_entry':str(off_diagonal),
            'required_other_events_covered':9, 'maximum_other_events_covered':6,
            'degree_profile_classes_without_degree_two':len(no_degree_two),
            'cubic_pair_classes_excluded_by_theorem77':len(cubic),
            'remaining_necessary_degree_profile_classes':len(remaining),
            'remaining_profile_indices':remaining,
            'uniform_probabilities_alone_are_not_the_scalar_hypothesis':True}


if __name__ == '__main__':
    if not __debug__: raise RuntimeError('Do not use python -O')
    result=verify()
    print(json.dumps({k:v for k,v in result.items() if k != 'remaining_profile_indices'},indent=2))
