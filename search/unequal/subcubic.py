"""Replay the restriction on the three pairs of a (10,11,11) support."""

import gzip
import json
from pathlib import Path

from profiles import catalog
from unequal import build
from verify import verify


def check():
    shape = (10, 11, 11)
    records = catalog(shape, 1, 3)
    s = build(shape, records)
    print(shape, len(records), "oriented profiles", len(s.eq), "equations", len(s.pos), "slacks")
    with gzip.open(Path(__file__).with_name("maximal.json.gz")) as f:
        verify(s, json.load(f))


if __name__ == "__main__":
    check()
