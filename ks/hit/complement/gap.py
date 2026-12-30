"""Re-use the complementary-pair certificates with an error allowance.
Run alongside check.py and t1.xz through t10.xz.
"""

from pathlib import Path
import sys
import json
import lzma

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import CASES, inputs, check

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    for t in CASES:
        with lzma.open(Path(__file__).with_name(f"t{t}.xz"), "rt") as f:
            cert = json.load(f)
        a, b = check(inputs(t), cert)
        y, z, F = cert
        cost = sum(map(abs, y)) + sum(z)
        cost += sum(sum(map(abs, v)) ** 2 for M in F for v in M)
        upper = 500_000_000 * (a + 11 * b) + 2000 * cost
        print(t, upper)
        assert upper < 0
