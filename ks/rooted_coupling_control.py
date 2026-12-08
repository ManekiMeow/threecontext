"""Small numerical cross-check for the analytic counterexample in RESULTS §5.13.

Only the six-dimensional factor is constructed.  The 1296-dimensional
conclusions follow by projection and tensoring in Proposition 5.26.
"""
from itertools import combinations, product

import numpy as np
from scipy.optimize import linprog


def bases():
    psi = np.array([0., 0., 1.])
    height = 5**(-0.25)
    angles = np.arange(5) * (4*np.pi/5)
    v = np.column_stack((np.sqrt(1-height**2)*np.cos(angles),
                         np.sqrt(1-height**2)*np.sin(angles), np.full(5, height)))
    tangent = np.array([-np.sin(angles[4]), np.cos(angles[4]), 0.])
    triple = [np.stack((v[0], v[1], np.cross(v[0], v[1]))),
              np.stack((v[2], v[3], np.cross(v[2], v[3]))),
              np.stack((v[4], tangent, np.cross(v[4], tangent)))]
    doubled = [np.kron(np.eye(2), b) for b in triple]
    turns = 0.173 + 2*np.pi*np.arange(3)/3
    plane = np.sqrt(2/3)*np.column_stack((np.cos(turns), np.sin(turns), np.zeros(3)))
    axial = np.tile(psi/np.sqrt(3), (3, 1))
    w = np.block([[plane, axial], [axial, plane]])
    return np.array(doubled + [w])


def main():
    b = bases()
    assert np.allclose(b @ b.transpose(0, 2, 1), np.eye(6))
    gram = np.einsum('kid,ljd->kilj', b, b)
    for k, l in combinations(range(4), 2):
        assert np.max(np.abs(gram[k, :, l, :])) < 1-1e-8
    for k in range(3):
        for start in (0, 3):
            assert np.min(np.abs(gram[3, start:start+3, k, start:start+3])) > 1e-6

    # Verify the triangle inequality for every transversal in the doubled triple
    # and its strict violation by each of the six fourth-basis inputs.
    pentagon = {(0, 0), (0, 1), (1, 0), (1, 1), (2, 0)}
    for t in product(range(6), repeat=3):
        if all(abs(gram[k,t[k],l,t[l]]) > 1e-10 for k,l in combinations(range(3),2)):
            assert all(i//3 == t[0]//3 for i in t)
            assert sum((k,i%3) in pentagon for k,i in enumerate(t)) <= 2
    for j in range(6):
        offset = 3 if j < 3 else 0
        p = gram[3, j]**2
        score = sum(p[k, offset+i] for k,i in pentagon) - 2*sum(p[0, offset:offset+3])
        assert abs(score - (np.sqrt(5)-2)/3) < 1e-12

    # Independent finite LP check of maximally mixed marginals on the single gadget
    # (four bases, six outcomes each).
    tuples = [t for t in product(range(6), repeat=4)
              if all(abs(gram[k,t[k],l,t[l]]) > 1e-10 for k,l in combinations(range(4),2))]
    matrix = np.zeros((24, len(tuples)))
    for column, t in enumerate(tuples):
        for k, i in enumerate(t):
            matrix[6*k+i, column] = 1
    fit = linprog(np.zeros(len(tuples)), A_eq=matrix, b_eq=np.full(24, 1/6), bounds=(0, None))
    assert fit.success and np.max(np.abs(matrix @ fit.x - 1/6)) < 1e-9
    print('Six bad roots verified; uniform marginals feasible;', len(tuples), 'factor K4s.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    main()
