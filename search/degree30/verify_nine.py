"""Replay the certificate excluding minimum side degree 3 and total degree at most 9."""
import gzip
import json
from pathlib import Path

from verify_wide import problem, verify


DEGREES = [(a, b) for a in range(3, 5) for b in range(a, 10-a)]
FILE = Path(__file__).with_name('nine.json.gz')


if __name__ == '__main__':
    verify(problem(DEGREES), json.loads(gzip.decompress(FILE.read_bytes())))
