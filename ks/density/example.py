"""A graph at dimension 21 that passes the pair totals but fails orthogonal rank."""
from itertools import combinations, product
from collections import Counter

vertices = list(product(range(4), range(3), range(7)))
parts = [{x for x in vertices if x[0] == i} for i in range(4)]


def contact(x, y):
    if x[0] > y[0]:
        return contact(y, x)
    i, c, t = x
    j, b, u = y
    if i == j or c == b:
        return False
    if (u-t) % 7 in {0, 1, 2, 5, 6}:
        return True
    return i//2 == j//2 and (b-c) % 3 == 1 and (u-t) % 7 == 3


def verify():
    N = {x: {y for y in vertices if contact(x, y)} for x in vertices}
    for x in vertices:
        if sorted(len(N[x] & part) for part in parts) != [0, 10, 10, 11]:
            raise ArithmeticError(x)
    contacts = orthogonal = 0
    common_sizes = Counter()
    for x, y in combinations(vertices, 2):
        if (x in N[y]) != (y in N[x]):
            raise ArithmeticError('asymmetry')
        if x[0] == y[0]:
            continue
        if y not in N[x]:
            orthogonal += 1
            continue
        contacts += 1
        common = N[x] & N[y]
        for j in range(4):
            if j not in {x[0], y[0]}:
                common_sizes[len(common & parts[j])] += 1
        if any(common & N[z] for z in common):
            raise ArithmeticError('K4')
    clique = [x for x in vertices if x[1] == 0]
    if len(clique) != 28 or any(y in N[x] for x, y in combinations(clique, 2)):
        raise ArithmeticError('clique')
    if min(common_sizes) < 3 or (contacts, orthogonal) != (1302, 1344):
        raise ArithmeticError('counts')
    print(contacts, 'contacts and', orthogonal, 'orthogonal cross pairs')
    print('Common neighbours per remaining basis:', sorted(common_sizes.items()))
    print('No contacting K4. Orthogonality clique size:', len(clique))


if __name__ == '__main__':
    verify()
