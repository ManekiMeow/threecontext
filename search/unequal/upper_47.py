"""Five projected-pair duals followed by 22 compressed reflected-flow tests."""

import gzip
import json
import sys
from pathlib import Path
from collections import Counter

from upper_48 import combined, sequences, verdict
from dense_compact import problem
from tt_30 import check, certificate

FILE = Path(__file__).with_suffix(".json.gz")


def lists(labels):
    return [tuple(map(int, z)) for z in labels.split()]


MAIN = lists("4455555555 3555555555 4445555556 4444555566")
EXTRA = [
    lists(
        "4445555556 4444555566 3555555555 3455555556 4444455666 4444555557 3445555566 4444455567 4444446666 4444455558"
    ),
    lists("4445555556 4444555566 3455555556 4444555557"),
    lists("4444555566 3455555556 4444555557 4444455666"),
    [],
]


def run(create=False):
    if not __debug__:
        raise ValueError("use ordinary assertions")
    if create:
        from generate import solve, round_dual

        data = []
    else:
        data = json.loads(gzip.decompress(FILE.read_bytes()))
    seqs = list(sequences(48))
    assert len(seqs) == 65 and all(q in seqs for q in MAIN)

    def avg():
        yield combined([q for q in seqs if q not in MAIN])
        for i, p in enumerate(MAIN):
            yield combined([q for q in seqs if q not in MAIN[: i + 1] and q not in EXTRA[i]], p)

    for i, s in enumerate(avg()):
        if create:
            z = solve(
                s, options={"direct_solve_method": "faer", "static_regularization_constant": 1e-6}
            )
            data.append(round_dual(s, z))
        if not verdict(s, data[i]):
            raise ValueError(i)
        print("verified", len(s.ids), "variables,", len(s.blocks), "Gram blocks", flush=True)
    counts = Counter()
    for j, p in enumerate(MAIN):
        for q in [p] + EXTRA[j]:
            i += 1
            assert q in seqs
            P = [dict(Counter(R)) for R in (p, q)]
            if create:
                for level in (0, 1):
                    s = problem(P, level)
                    try:
                        c = certificate(s)
                        data.append([level, c])
                        break
                    except ValueError:
                        if level == 1:
                            raise
            level, c = data[i]
            if level not in (0, 1):
                raise ValueError("mode")
            s = problem(P, level)
            counts[level] += 1
            print(
                "".join(map(str, p)), "".join(map(str, q)), level, s.size, check(s, c), flush=True
            )
    if i + 1 != len(data):
        raise ValueError("coverage")
    print("compressed flows", dict(counts))
    if create:
        FILE.write_bytes(gzip.compress(json.dumps(data, separators=(",", ":")).encode(), mtime=0))


if __name__ == "__main__":
    run("--generate" in sys.argv)
