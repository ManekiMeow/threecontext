"""Expand the two squares of DOUBLETON.md on unrestricted pair incidences."""
from fractions import Fraction


def check():
    # Order psi, x, y, common B, common C, private B1 B2 C1 C2.
    # Free real products: xU, yU, xD, yD, B1 C2, B2 C1.
    v = [5, 11, 11, -10, -6, -7, -7, -3, -3]
    w = [0, 11, -11, 0, 0, -7, 7, -7, 7]
    gram = {(i, i): {i: 1} for i in range(9)}
    gram.update({(0, i): {i: 1} for i in range(1, 9)})
    for i in (0, 1):
        for j in (0, 1):
            free = 9 + 2 * j + i
            gram[1+i, 3+j] = {free: 1}
            gram[1+i, 5+2*j+i] = {1+i: 1, free: -1}
    gram[5, 8] = {13: 1}
    gram[6, 7] = {14: 1}
    coeff = [0] * 15
    for (i, j), row in gram.items():
        factor = (7 * v[i] * v[j] + 3 * w[i] * w[j]) * (1 if i == j else 2)
        for k, weight in row.items():
            coeff[k] += factor * weight
    if coeff != [175, -484, -484, 0, -168] + [0] * 10:
        raise ValueError(coeff)
    gap = Fraction(249,250)*(Fraction(484,5)+Fraction(868,11))-175
    if gap <= 0 or 168+7*(11-1)**2 != 868:
        raise ValueError(gap)
    print("Both squared norms expanded. Strict gap at relative radius 1/250:", gap)


if __name__ == "__main__":
    check()
