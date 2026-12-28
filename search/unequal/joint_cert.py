"""Rebuild and verify integer separators for the joint model. No optimizer needed."""

import gzip
import json
from pathlib import Path

import joint
from joint_spectral import root
from unequal import total
from verify import verify

HERE = Path(__file__).parent
A = (10, 10, 11)
C = (11, 10, 10)


def count(s, o, predicate):
    return o[0] * total(
        root(s, o, d, "r") for d in sorted({p.degree() for p in s.views[o].rows(0)}) if predicate(d)
    )


def test(name):
    s = joint.problem(A, 3, 4, refine="full", covariance="full")
    if name == "c44":
        s.pos.append(count(s, C, lambda d: d == (4, 4)) - 2 * s.one)
    elif name == "tt31":
        s.pos.append(s.one - count(s, A, lambda d: d[0] == 4))
    elif name == "mixed72":
        s.pos.append(count(s, A, lambda d: d[1] == 4) - 6 * s.one)
    elif name == "tt36":
        s.pos.append(count(s, A, lambda d: d[0] == 4) - 6 * s.one)
    else:
        raise ValueError(name)
    return s


def path(name):
    return HERE / f"joint_{name}.json.gz"


def check(name):
    s = test(name)
    with gzip.open(path(name), "rt") as f:
        cert = json.load(f)
    print(name, flush=True)
    verify(s, cert)


if __name__ == "__main__":
    check("c44")
    check("tt36")
    check("tt31")
    check("mixed72")
