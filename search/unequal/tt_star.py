"""Small block determinants at the high-degree boundary of TT_DISTANCE.md."""

from itertools import product
from order_eleven import block, parts, weight
from tt_sign_upper import det


def reduced(a, rows):
    return all(a[i] != a[i + 1] or rows[i] <= rows[i + 1] for i in range(len(a) - 1))


def star(p, q, v):
    # Quotient on the constant vectors of the blocks. Other eigenvalues are 8.
    n = len(p)
    sizes = p + q
    h = [3] * n + [-1] * len(q)
    matrix = [[11] + [a * b for a, b in zip(h, sizes)]]
    for i, k in enumerate(sizes):
        row = [h[i]]
        for j, l in enumerate(sizes):
            if i == j:
                row.append(8 + 3 * k)
            elif i < n <= j:
                row.append(l * v[i][j - n])
            elif j < n <= i:
                row.append(l * v[j][i - n])
            else:
                row.append(-l)
        matrix.append(row)
    return 8 ** (10 - len(sizes)) * det(matrix)


def check():
    for j in range(6, 11):
        target = ((304 if j == 6 else 289) * 1024) ** 2
        count = 0
        best = 0
        for p, q in product(parts(j), parts(10 - j)):
            t = sum(map(weight, p), start=weight(0))
            u = sum(map(weight, q), start=weight(0))
            x = block(p) * (11 - 9 * t / (1 - t))
            y = block(q) * (11 - u / (1 - u))
            if min(block(q) * x, block(p) * y, x * y / 11) < target:
                continue
            for v in product(product((-1, 3), repeat=len(q)), repeat=len(p)):
                if not reduced(p, v) or not reduced(q, tuple(zip(*v))):
                    continue
                count += 1
                best = max(best, star(p, q, v))
        assert best < target
        print(j, count, best // 1024**2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
