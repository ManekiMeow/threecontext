"""Audit the unrestricted third context in the local triple argument."""

import gzip
import json
from unittest.mock import patch

import unique_triple as proof
from audit_five import expand, unique
from audit_seven import check_entries
from verify import residual


def arbitrary(sizes, *other):
    # A different placeholder must make no difference to the generated rows.
    return original([100] + sizes[1:], *other)


original = proof.Model


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    with gzip.open(proof.FILE, "rt") as f:
        data = json.load(f, object_pairs_hook=unique)
    count = 0
    for name in proof.TESTS:
        model = proof.system(name)
        with patch.object(proof, "Model", arbitrary):
            check = proof.system(name)
        for key in ("ids", "eq", "pos", "blocks"):
            assert getattr(model, key) == getattr(check, key)
        cert = data.pop(name)
        r = expand(model, cert)
        c, v = residual(model, cert)
        assert [c] + [v.get(i, 0) for i in range(1, len(r))] == r
        for key, j in model.ids.items():
            if key[:2] == ("tr", 0):
                assert r[j] == 0
        assert max(model.n[1:]) <= 7
        upper = c + 10 * sum(map(abs, r[1:]))
        assert upper < 0
        matrix = [[model.adj(i, j) for j in model.V] for i in model.V]
        count += check_entries(model, matrix)
        print(name, upper)
    assert not data
    print(count, "column pairs, matching integer residuals and placeholder independence checks")


if __name__ == "__main__":
    main()
