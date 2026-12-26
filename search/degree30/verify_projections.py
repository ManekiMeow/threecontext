"""Standard-library-only check of the projection extension."""
from pathlib import Path
import json

from projections import Projected
from verify import DEGREES, verify

FILE = Path(__file__).with_name('projections.json')


def problem():
    s = Projected()
    s.build(DEGREES)
    return s


if __name__ == '__main__':
    verify(problem(), json.loads(FILE.read_text()))
