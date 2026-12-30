"""Upper bounds on triple mass in the two remaining profiles. See FIVE_ROW.md."""

import argparse
import gzip
import json
from pathlib import Path

from six_from_eleven import system, verify
from unequal import total

FILE = Path(__file__).with_suffix(".json.gz")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true")
    generate = parser.parse_args().generate
    if not __debug__:
        parser.error("run with assertions enabled")
    from verify import residual

    from audit_five import expand, unique

    certs = (
        {}
        if generate
        else json.loads(gzip.decompress(FILE.read_bytes()), object_pairs_hook=unique)
    )
    for h in (1, 2):
        name = f"2-{h}22"
        z = system(2, (h, 2, 2), ())
        assert [z.n[i] for i in z.C[0]] == [1, 1, 1, 7]
        z.pos.append(1000 * total(z.p(i) for i in range(3)) - 271 * z.one)
        if generate:
            import joint_solve as js

            dual = js.solve(z, {}, eps=1e-8, shift=True, reg=1e-6)
            js.polish(z, {}, dual)
            certs[name] = js.round_dual(z, dual, 10**11, target=False)
        print(name)
        verify(z, certs[name])
        c, v = residual(z, certs[name])
        alt = expand(z, certs[name])
        assert alt == [c] + [v.get(i, 0) for i in range(1, len(z.ids))]
        assert c + 10 * sum(map(abs, alt[1:])) < 0
    assert len(certs) == 2
    if generate:
        FILE.write_bytes(
            gzip.compress(json.dumps(certs, separators=(",", ":")).encode(), mtime=0)
        )


if __name__ == "__main__":
    main()
