"""Signed witness coefficients of the comparable-triple matrices."""
import json
from pathlib import Path

from verify_comparable_triples import cases, local
from verify_leaf_triples import check
from verify_two_hall import leading_minors


def signed(masks, data):
    check(masks, data, local)
    lower = data[2]
    n = len(lower)
    matrix = [[lower[max(i, j)][min(i, j)] for j in range(n)] for i in range(n)]
    det = list(leading_minors(matrix))[-1]
    minor = list(leading_minors([r[1:] for r in matrix[1:]]))[-1]
    m = len(masks)
    q = {}
    for i, mask in enumerate(masks[:3]):
        for j in range(4):
            if mask >> j & 1:
                q[i, j] = 2*sum(matrix[3*i+a][3*(m+j)+b]
                                for a, b in ((1, 2), (2, 1), (2, 2)))
    if min(q.values()) <= 0 or 4000*9*det <= max(q.values())*minor:
        raise ValueError("insufficient signed bound")
    if masks == (7, 11, 15):
        if q[2, 0] != q[2, 1] or 125*9*det <= 3*q[2, 0]*minor:
            raise ValueError("insufficient bound for a full row")
    if masks == (3, 14, 15):
        if 125*9*det <= max(q.values())*minor:
            raise ValueError("insufficient bound for the middle pattern")


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("comparable_triples.json").read_text())
    for masks, cert in zip(cases(), data, strict=True):
        signed(masks, cert)
    print("All signed witness bounds verified.")
