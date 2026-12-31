"""Reconstruct the additional direct tests and the inventory of open triple populations."""

from collections import Counter
import gzip
import json

import six_triples as proof
from audit_across import conditions
from audit_five import expand, unique
from audit_six_roles import contacts
from six_roles import key


def main():
    from verify import residual

    if not __debug__:
        raise RuntimeError("Enable assertions")
    with gzip.open(proof.FILE, "rt") as fp:
        data = json.load(fp, object_pairs_hook=unique)
    original = {key(s, c) for s, c, _ in proof.before()}
    left = {key(s, c) for s, c, _ in proof.remaining()}
    assert len(original) == 123 and len(left) == 98
    assert left.isdisjoint(data) and set(data) | left == original
    for s, c, op in proof.cases():
        z = proof.build(s, c, op)
        pairs = conditions(z, *contacts(s, c), order=(10, 10, 11))
        witness = data.pop(key(s, c))
        row = expand(z, witness)
        k, v = residual(z, witness)
        assert row == [k] + [v.get(i, 0) for i in range(1, len(z.ids))]
        upper = k + 10 * sum(map(abs, row[1:]))
        assert upper < 0
        print(key(s, c), pairs, upper, flush=True)
    assert not data
    print(Counter(s for s, c, op in proof.remaining()))


if __name__ == "__main__":
    main()
