"""Optional proposal of a fresh certificate. Use verify_wide.py for exact replay."""
import gzip
import json

from generate_projections import generate
from verify_wide import FILE, problem, verify


if __name__ == '__main__':
    cert = generate(problem(), check=verify)
    data = (json.dumps(cert, separators=(',', ':')) + '\n').encode()
    FILE.write_bytes(gzip.compress(data, mtime=0))
