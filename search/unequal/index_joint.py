"""Trace the actual rows and coordinates in the joint models. See JOINT_INDEX.md."""

import argparse
import gc
import gzip
import json
import os
import re
import sys
from collections import Counter
from contextlib import contextmanager
from functools import cache
from itertools import permutations, product
from math import gcd
from pathlib import Path
from unittest.mock import patch

import audit_joint_cert as audit
import joint_short
from unequal import Bank

from verify import residual  # isort: skip

HERE = Path(__file__).resolve().parent
SHORT = ("short44", "short12", "short15", "short34", "tt31", "disp", "min13", "sum14")


DIRECTIONAL = {
    "34": ("localize", "cycles"),
    "X": ("localize",),
    "Y": ("localize", "cycles", "triples", "paths", "frames", "intervals"),
    "Z": ("localize", "cycles", "triples", "paths", "frames", "intervals"),
    "XY": ("localize", "cycles", "triples", "paths", "frames", "intervals"),
    "XZ": (
        "localize",
        "cycles",
        "triples",
        "paths",
        "frames",
        "conditional",
        "coverage",
        "packing",
        "intervals",
    ),
    "YZ55": ("localize", "cycles", "triples", "paths", "frames", "conditional", "intervals"),
    "XYZ55": ("localize", "cycles", "triples", "paths", "frames", "conditional", "intervals"),
    "YZ": (
        "localize", "cycles", "triples", "paths", "frames",
        "conditional", "variance", "strata", "intervals",
    ),
    "XYZ": (
        "localize", "cycles", "triples", "paths", "frames",
        "conditional", "variance", "intervals",
    ),
}


def profiles(case, no44=False):
    """Independent 3–5 pair domain, using only expansion, maximality and no merger."""
    out = set()

    def fits(b, c, i, j):
        if case.endswith("55") and 11 in (b, c) and 5 in (i, j) and i != j:
            return False
        if i + j > b + c - 11 or (no44 and i == j == 4):
            return False
        for target, degree in ((b, i), (c, j)):
            family = "X" if b == c == 10 else "Y" if target == 11 else "Z"
            if degree == 5 and family not in case:
                return False
        return True

    for order in set(permutations((10, 10, 11))):
        a, b, c = order
        for i, j, k, l in product(range(3, 6), repeat=4):
            if not fits(b, c, i, j):
                continue
            if fits(a, c, k, l):
                for h in range(min(j, l) + 1):
                    edge = h == 0
                    cells = ((0, k - edge, 0), (i - edge, 0, 0), (j - h, l - h, h))
                    out.add((order, 1, edge, cells))
            if not fits(b, c, k, l):
                continue
            for m, n in product(range(min(i, k) + 1), range(min(j, l) + 1)):
                if i == m == k or j == n == l or (i == m) != (l == n) or (k == m) != (j == n):
                    continue
                groups = ((b, i + k - m, n), (c, j + l - n, m))
                if any(
                    h and (h + u > b + c - 11 or size - u < 3 + (h > 1)) for size, u, h in groups
                ):
                    continue
                cells = ((0, 0, 0), (i - m, k - m, m), (j - n, l - n, n))
                out.add((order, 0, False, cells))
    return out


def domain_check():
    import joint_five

    assert set(joint_five.CASES) == {"X", "Y", "Z", "XY", "XZ", "YZ", "XYZ"}
    for case in ("34", "YZ55", "XYZ55", *joint_five.CASES):
        expected = profiles(case)
        if expected != joint_five.records(case):
            raise ValueError(f"{case} profile domain changed")
        print(f"{case} {len(expected)} ordered profiles")
    import joint_catalog

    reduced = joint_catalog.prune(
        {
            row
            for row in joint_five.records("34")
            if all(d != (4, 4) for o, d in joint_catalog.marks(row))
        }
    )
    assert reduced == profiles("34", True)
    print(f"34 without double fours {len(reduced)} ordered profiles")


def check_domains(s, label):
    no44 = label in ("short12", "short15", "short34", "min13", "sum14")
    actual = [
        (o, p.colours[1], bool(p.edges), p.counts)
        for o, v in s.views.items()
        for p in v.pairs.values()
    ]
    assert len(set(actual)) == len(actual)
    assert set(actual) == profiles("34" if label in SHORT else label, no44)
    atoms = set()
    if no44:
        for u, v, w in product(range(8), repeat=3):
            left = (7 - u - v, 3 + v, u, 0)
            right = (7 - u - w, 3 + w, u, 0)
            n = left + right + (11 - v - w, w, v, 0)
            if min(n) < 0 or left > right:
                continue
            if label != "short12" and label != "short15" and not 13 <= 6 + 2 * u + v + w <= 14:
                continue
            if label in ("min13", "sum14") and not 2 <= u <= (4 if label == "min13" else 3):
                continue
            atoms.add(n)
    assert atoms == {k[1] for k in s.ids if k[0] == "inventory"}
    assert audit.list_domain(atoms) == {k for k in s.ids if k[0] == "degree_list"}

    masses = set()
    for atom in atoms:
        for start in range(0, 12, 4):
            ks = range(start, start + 4)
            last = max(ks, key=atom.__getitem__)
            masses.update(("inventory_mass", atom, k) for k in ks if k != last and atom[k])
    assert masses == {k for k in s.ids if k[0] == "inventory_mass"}

    # Check the final hypothesis as an indexed form, independently of the builder.
    if label in audit.CASES:
        audit.check_hypothesis(s, label)
    elif label in SHORT:

        def root(d, o=(10, 10, 11)):
            return s.ids["spectral", "root", "r", o, d]

        if label == "short44":
            row = {0: -1, root((4, 4)): 20, root((4, 4), (11, 10, 10)): 11}
        elif label == "short34":
            row = {0: -4, root((4, 3)): 10}
        else:
            sign = 1 if label == "short15" else -1
            row = {0: -sign * int(label[-2:]), root((3, 4)): sign * 20, root((4, 3)): sign * 20}
        assert s.pos[-1] == row

    # Identify the unit inequalities by provenance so further rows can follow them.
    unit = [row for row, (_, fn, _) in zip(s.pos, s.pos.origins, strict=True) if fn == "unit_rows"]
    if label in ("tt31", "disp"):
        assert not unit
        return
    expected = []
    for key, i in s.ids.items():
        if key[:2] == ("spectral", "word"):
            assert set(key[-1]) <= set("abc")
        elif key[0] == "inc_A":
            assert 1 <= key[-2] <= key[-1] <= 8
        elif len(key) == 4 and key[2] == "cross":
            (colours, edge, cells), side = key[1], key[3]
            assert not edge and side not in colours and cells[side][2] > 0
        else:
            continue
        expected.extend([{0: 1, i: -1}, {0: 1, i: 1}])
    assert Counter(frozenset(row.items()) for row in unit) == Counter(
        frozenset(row.items()) for row in expected
    )


def check_localized(s):
    """Match the two signed rows to their exact degree frequencies by coordinate index."""
    actual = [
        row
        for row, (file, fn, _) in zip(s.pos, s.pos.origins, strict=True)
        if file == "joint_five.py" and fn == "localize"
    ]
    expected = []
    for key, j in s.ids.items():
        family = column(key)
        if family not in ("spectral.word", "inc_A", "simplex", "simplex_energy", "rect_mix"):
            continue
        cap = 10 if family.startswith("simplex") else 4 if family == "rect_mix" else 1
        (a, b, c), d = key[2:4] if family == "spectral.word" else key[1:3]
        o, h = min(((a, b, c), d), ((a, c, b), d[::-1]))
        r = s.ids["spectral", "root", "r", o, h]
        expected.extend([{r: cap, j: 1}, {r: cap, j: -1}])
    assert expected and actual == expected


@cache
def location(code, line):
    return os.path.relpath(code.co_filename, HERE), code.co_qualname, line


def source(frame):
    while frame.f_code.co_name.startswith("<") or frame.f_code.co_qualname in (
        "View.var",
        "arrow",
        "gram",
        "word_blocks.<locals>.matrix",
    ):
        frame = frame.f_back
    return location(frame.f_code, frame.f_lineno)


class Traced(list):
    """Keep provenance parallel to each live list, including deletions and replacements."""

    def __init__(self, rows=(), origins=()):
        super().__init__(rows)
        self.origins = list(origins)

    def append(self, item):
        self.origins.append(source(sys._getframe(1)))
        super().append(item)

    def extend(self, items):
        n = len(self)
        super().extend(items)
        self.origins.extend([source(sys._getframe(1))] * (len(self) - n))

    def __setitem__(self, i, item):
        if isinstance(i, slice):
            raise NotImplementedError("slice replacement")
        self.origins[i] = source(sys._getframe(1))
        super().__setitem__(i, item)

    def unsupported(self, *args, **kwargs):
        raise NotImplementedError("untraced mutation")

    sort = reverse = clear = remove = insert = __iadd__ = __imul__ = unsupported

    def pop(self, i=-1):
        self.origins.pop(i)
        return super().pop(i)

    def __delitem__(self, i):
        del self.origins[i]
        super().__delitem__(i)


def dedup_origins(before, after, kind):
    """Match the first source for each retained primitive row in insertion order."""
    j = 0
    for row, origin in zip(before, before.origins, strict=True):
        if j == len(after):
            break
        # Bank.dedup makes the first nonzero coefficient positive for equations.
        target = after[j]
        if len(row) < len(target) or next(iter(target)) not in row:
            continue
        den = gcd(*row.values())
        if den and kind == "eq" and row[next(iter(target))] < 0:
            den = -den
        if (
            den
            and all(row.get(i) == den * v for i, v in target.items())
            and all(i in target or not v for i, v in row.items())
        ):
            yield origin
            j += 1
    if j != len(after):
        raise ValueError(f"{kind} deduplication changed at row {j}")


@contextmanager
def trace():
    init, var, dedup = Bank.__init__, Bank.var, Bank.dedup

    def start(s, shape):
        s.columns = []
        init(s, shape)
        for k in ("eq", "pos", "blocks"):
            if getattr(s, k):
                raise ValueError("untraced initializer rows")
            setattr(s, k, Traced())

    def coordinate(s, *name):
        n = len(s.ids)
        x = var(s, *name)
        if len(s.ids) != n:
            s.columns.append(source(sys._getframe(1)))
        return x

    def simplify(s):
        old = {"eq": s.eq, "pos": s.pos}
        dedup(s)
        for k, before in old.items():
            after = getattr(s, k)
            setattr(s, k, Traced(after, dedup_origins(before, after, k)))

    with (
        patch.object(Bank, "__init__", start),
        patch.object(Bank, "var", coordinate),
        patch.object(Bank, "dedup", simplify),
    ):
        yield


def column(name):
    if isinstance(name[0], tuple):
        key = name[1] if isinstance(name[1], str) else name[2]
        return str(key) if isinstance(key, str) else "cell"
    return ".".join(name[:2]) if name[0] in ("spectral", "joint") else name[0]


def rows(s, cert, intervals):
    """Emit every row and coordinate. Used means a direct nonzero multiplier or residual."""
    if cert is not None:
        assert set(cert) == {"equalities", "nonnegative", "factors"}
        c, r = residual(s, cert)
        if intervals:
            from joint_intervals import Bounds

            bounds = Bounds(s)
            bounds.refine(4)
            error = bounds.upper(r)
            if error is None or c * bounds.D + error >= 0:
                raise ValueError("no interval separation")
        elif c + 10 * sum(map(abs, r.values())) >= 0:
            raise ValueError("no strict separation")
    for kind, bank, key in (
        ("E", s.eq, "equalities"),
        ("P", s.pos, "nonnegative"),
        ("G", s.blocks, "factors"),
    ):
        if len(bank) != len(bank.origins):
            raise ValueError("lost row origins")
        for i, origin in enumerate(bank.origins):
            used = None
            if cert is not None:
                value = cert[key][i]
                used = any(map(any, value)) if kind == "G" else bool(value)
            yield origin, kind, i, used
    for i, ((name, index), origin) in enumerate(zip(s.ids.items(), s.columns, strict=True)):
        if i != index:
            raise ValueError("column order changed")
        used = None if cert is None else i == 0 or bool(r.get(i))
        yield origin, "V." + column(name), i, used


def proofs():
    """Read the proof and bound keys directly from the two sets of tables in the note."""
    note = HERE / "JOINT_INDEX.md"
    sources, columns = set(), set()
    keys = sources
    for line in note.read_text().splitlines():
        if line.startswith("## Coordinate bounds"):
            keys = columns
        if not line.startswith("| `"):
            continue
        _, names, body, _ = line.split("|")
        links = re.findall(r"\]\(([^)]*)\)", body)
        assert links, names
        for link in links:
            filename, _, anchor = link.partition("#")
            path = HERE / filename if filename else note
            assert path.is_file(), link
            if anchor:
                headings = [
                    h.lstrip("# ").lower()
                    for h in path.read_text().splitlines()
                    if h.startswith("#")
                ]
                assert anchor in {
                    re.sub(r"[^a-z0-9 -]", "", h).replace(" ", "-") for h in headings
                }, link
        keys.update(re.findall(r"`([\w.]+)`", names))
    return sources, columns


def inspect(case, args, sources, columns):
    directional = case not in SHORT
    with trace():
        if directional:
            import joint_five

            s = joint_five.model(case, args.fixed, args.edges)
            from joint_five_check import finish, parse

            # Inherit defaults for any additional optional tests the checker learns.
            options = parse().parse_args([case])
            vars(options).update(vars(args))
            options.case = case
            finish(s, options)
            if args.localize:
                check_localized(s)
            path = HERE / f"joint_five_{case}.json.gz"
        else:
            s = joint_short.model(case)
            path = joint_short.path(case)
    check_domains(s, case)
    cert = None
    if not args.model:
        with gzip.open(args.file or path, "rt") as f:
            cert = json.load(f, object_pairs_hook=audit.unique_object)
    counts = Counter()
    for (file, function, line), kind, i, used in rows(s, cert, args.intervals):
        assert Path(file).stem in sources, (file, function, line)
        assert not kind.startswith("V.") or kind[2:] in columns, kind
        if args.rows:
            mark = "." if used is None else str(int(used))
            print(case, kind, i, mark, f"{file}:{line}", function)
        for key in ((file, line, function, kind), ("TOTAL", 0, "", kind[0])):
            counts[key, "all"] += 1
            if used:
                counts[key, "direct"] += 1
    return counts


def report(stats, model):
    lines = [
        "See JOINT_INDEX.md for proofs by source and coordinate family.",
        "E equations, P nonnegative forms, G PSD blocks, V coordinates.",
        "Entries count all generated rows. No certificate tested."
        if model
        else "Entries count direct uses / total. V counts residuals plus the constant.",
        "Every row can also enter interval bounds in directional certificates.",
        "",
    ]
    table = [["Source", "Function", "Kind", *stats]]
    keys = sorted({key for data in stats.values() for key, _ in data})
    for key in keys:
        file, line, function, kind = key
        row = [f"{file}:{line}" if line else file, function, kind]
        for data in stats.values():
            n = data[key, "all"]
            count = str(n) if model else f"{data[key, 'direct']}/{n}"
            row.append(count if n else "-")
        table.append(row)
    width = [max(map(len, col)) for col in zip(*table, strict=True)]
    lines.extend(
        "  ".join(
            v.ljust(w) if i < 3 else v.rjust(w)
            for i, (v, w) in enumerate(zip(row, width, strict=True))
        )
        for row in table
    )
    return "\n".join(lines) + "\n"


def main():
    if not __debug__:
        raise ValueError("assertions required")
    import joint_five

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case", choices=(*SHORT, "34", "YZ55", "XYZ55", *joint_five.CASES))
    parser.add_argument("--file", type=Path, help="custom certificate, requires --case")
    parser.add_argument("--edges", type=int)
    parser.add_argument("--localize", action="store_true", help="add bounds marked by root degree")
    parser.add_argument("--cycles", action="store_true", help="add the four-cycle deficit rows")
    parser.add_argument(
        "--paths",
        action="store_true",
        help="include the added path, centered amplitude and defect constraints",
    )
    parser.add_argument(
        "--frames", action="store_true", help="add projected neighbor and four-path Gram blocks"
    )
    parser.add_argument(
        "--conditional", action="store_true", help="add count and private-list tests"
    )
    parser.add_argument("--coverage", action="store_true", help="add threshold and witness tests")
    parser.add_argument(
        "--packing", action="store_true", help="add list packing and centered Grams"
    )
    parser.add_argument("--transfer", action="store_true", help="couple path energies and labels")
    parser.add_argument("--variance", action="store_true", help="center lists over root events")
    parser.add_argument("--strata", action="store_true", help="split transfers by root degree")
    parser.add_argument("--means", action="store_true", help="bound projected class means")
    parser.add_argument("--list-frames", action="store_true", help="center the frame over roots")
    parser.add_argument("--balance", action="store_true", help="use quotient-free list tests")
    parser.add_argument("--triples", action="store_true", help="add three-list score rows")
    parser.add_argument(
        "--intervals", action="store_true", help="use four interval sweeps for the residual"
    )
    for family in "XYZ":
        parser.add_argument("--" + family, type=int)
    parser.add_argument("--model", action="store_true", help="trace without a certificate")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--domains", action="store_true", help="only compare ordered profile sets")
    mode.add_argument(
        "--rows", action="store_true", help="print zero-based row indices with direct-use flags"
    )
    mode.add_argument(
        "--check", action="store_true", help="compare all indexed tests to joint_index.txt"
    )
    args = parser.parse_args()
    args.fixed = {g: getattr(args, g) for g in "XYZ" if getattr(args, g) is not None}
    if (
        args.localize
        or args.cycles
        or args.triples
        or args.paths
        or args.frames
        or args.conditional
        or args.coverage
        or args.packing
        or args.transfer
        or args.variance
        or args.strata
        or args.means
        or args.list_frames
        or args.balance
        or args.intervals
    ) and (not args.case or args.case in SHORT):
        parser.error("these additions require a directional model, including case 34")
    if args.intervals and args.model:
        parser.error("--intervals requires a certificate")
    if args.check and (args.case or args.model):
        parser.error("--check requires all indexed certificates")
    if args.domains and (args.case or args.model):
        parser.error("--domains checks all directional profiles without building a model")
    if args.file and (not args.case or args.model):
        parser.error("--file requires a single certificate test")
    if args.fixed or args.edges is not None:
        if args.case not in joint_five.CASES or not args.fixed.keys() <= set(args.case):
            parser.error("count or edge restrictions require the corresponding directional case")
        if any(not 1 <= m <= (11 if g == "X" else 20) for g, m in args.fixed.items()):
            parser.error("occurrence counts must be positive and within the source populations")
        if not args.model and not args.file:
            parser.error("give the restricted certificate with --file")
    if args.domains:
        domain_check()
        return
    sources, columns = proofs()
    tests = [args.case] if args.case else (*SHORT, *DIRECTIONAL)
    stats = {}
    for case in tests:
        options = argparse.Namespace(**vars(args))
        options.case = case
        if not args.case:
            for flag in DIRECTIONAL.get(case, ()):
                setattr(options, flag, True)
        stats[case] = inspect(case, options, sources, columns)
        gc.collect()
    if args.rows:
        return
    text = report(stats, args.model)
    if not args.case:
        text = (
            "".join(
                f"{case} uses " + " ".join("--" + flag for flag in flags) + ".\n"
                for case, flags in DIRECTIONAL.items()
            )
            + text
        )
    if args.check:
        if text != (HERE / "joint_index.txt").read_text():
            raise ValueError("source sites or multiplicities differ from joint_index.txt")
        print(f"{len(tests)} separators checked, all source sites and multiplicities match.")
    else:
        if args.case and args.case not in SHORT:
            flags = [
                "--" + name.replace("_", "-")
                for name in (
                    "localize",
                    "cycles",
                    "triples",
                    "paths",
                    "frames",
                    "conditional",
                    "coverage",
                    "packing",
                    "transfer",
                    "variance",
                    "strata",
                    "means",
                    "list_frames",
                    "balance",
                    "intervals",
                    "model",
                )
                if getattr(args, name)
            ]
            if args.edges is not None:
                flags.append(f"--edges {args.edges}")
            flags.extend(f"--{g} {m}" for g, m in args.fixed.items())
            print("Directional test", "--case", args.case, *flags)
        print(text, end="")


if __name__ == "__main__":
    main()
