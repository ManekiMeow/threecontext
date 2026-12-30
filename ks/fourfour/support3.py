"""Replay the 51 support-three cases for the four-row theorem."""

import gzip
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check


def small(masks):
    a, b, c, d = masks
    return (a | b | c | d).bit_count() <= 3


if __name__ == "__main__":
    labels = {m for m in check.cases() if small(m)}
    tests = [v for v in check.planned() if small(v[0])]
    if len(labels) != 51 or {v[0] for v in tests} != labels:
        raise ValueError("unexpected label set")
    for test in tests:
        if test[1:] != ("R", check.ALL):
            raise ValueError("unexpected test")
        name = check.case_name(test)
        with gzip.open(Path(__file__).with_name(name + ".json.gz"), "rt") as f:
            print(name, *check.check(test, json.load(f)), flush=True)
