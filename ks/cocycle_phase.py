"""Exact phase-cocycle screen for four bases with cyclic support masks (RESULTS.md, remark after Prop. 5.22).

Bases B_0..B_3 of C^p are indexed by Z_p, p odd, and U_kl = B_k^* B_l has its nonzero
entries exactly at (i, i+s), s in S_kl.  Write D_kl(s) for the product over i of the
phases of U_kl(i, i+s), and theta_kl(s) for arg D_kl(s) / 2pi.  The identity
U_kl U_lm = U_km (with U_kk = I) gives, for every t:

  * zero entry, two paths s, s':  theta_kl(s) + theta_lm(t-s) - theta_kl(s') - theta_lm(t-s') = 1/2;
  * nonzero entry, one path s:    theta_km(t) = theta_kl(s) + theta_lm(t-s);

modulo 1, with theta_lk(s) = -theta_kl(-s) and theta_kk(0) = 0.  The system is solvable
over R/Z iff every integer combination of the relations that cancels all variables has an
even number of 1/2 right-hand sides (counted with multiplicity).  The script decides this by
unimodular integer row reduction, carrying the right-hand side mod 2, and prints a
certificate when the system is unsolvable.  Unsolvable means no realization has exactly
this support; solvable is inconclusive.
"""
import argparse
from itertools import permutations
import json
from pathlib import Path


def relations(p, sets):
    S = {}
    for key, offsets in sets.items():
        k, l = int(key[0]), int(key[1])
        S[k, l] = frozenset(a % p for a in offsets)
        S[l, k] = frozenset((-a) % p for a in offsets)
    for k in range(4):
        S[k, k] = frozenset([0])
    index = {}
    for k in range(4):
        for l in range(k + 1, 4):
            for s in sorted(S[k, l]):
                index[k, l, s] = len(index)

    def add(row, k, l, s, sign):
        if k == l:
            return
        key, sign = ((k, l, s), sign) if k < l else ((l, k, (-s) % p), -sign)
        j = index[key]
        row[j] = row.get(j, 0) + sign
        if row[j] == 0:
            del row[j]

    rows, direct = [], []
    for k, l, m in [(k, l, m) for k in range(4) for l in range(4) for m in range(4) if k != l and l != m]:
        for t in range(p):
            paths = [s for s in sorted(S[k, l]) if (t - s) % p in S[l, m]]
            label = (k, l, m, t, tuple(paths))
            if t in S[k, m]:
                if not paths:
                    direct.append(('nonzero entry without a path', label))
                elif len(paths) == 1:
                    row = {}
                    add(row, k, m, t, 1)
                    add(row, k, l, paths[0], -1)
                    add(row, l, m, (t - paths[0]) % p, -1)
                    rows.append((row, 0, label))
            elif len(paths) == 1:
                direct.append(('zero entry with one path', label))
            elif len(paths) == 2:
                (s, u), row = paths, {}
                add(row, k, l, s, 1)
                add(row, l, m, (t - s) % p, 1)
                add(row, k, l, u, -1)
                add(row, l, m, (t - u) % p, -1)
                rows.append((row, 1, label))
    return index, rows, direct


def obstruction(rows):
    """Return an integer combination {row: coefficient} killing every variable with odd parity, or None."""
    work = [[dict(row), parity, {r: 1}] for r, (row, parity, _) in enumerate(rows)]
    by_col = {}
    for r, (row, _, _) in enumerate(work):
        for j in row:
            by_col.setdefault(j, set()).add(r)
    active = set(range(len(work)))

    def subtract(target, source, q):
        rt, rs = work[target], work[source]
        for j, a in rs[0].items():
            b = rt[0].get(j, 0) - q * a
            if b:
                if j not in rt[0]:
                    by_col[j].add(target)
                rt[0][j] = b
            else:
                del rt[0][j]
                by_col[j].discard(target)
        rt[1] ^= (q & 1) & rs[1]
        for r, a in rs[2].items():
            b = rt[2].get(r, 0) - q * a
            if b:
                rt[2][r] = b
            else:
                del rt[2][r]

    for j in sorted(by_col):
        while True:
            holders = [r for r in by_col[j] if r in active]
            if len(holders) <= 1:
                break
            pivot = min(holders, key=lambda r: (abs(work[r][0][j]), len(work[r][0]), r))
            a = work[pivot][0][j]
            for r in holders:
                if r != pivot:
                    subtract(r, pivot, work[r][0][j] // a)
        if holders:
            active.discard(holders[0])
        for r in list(active):
            if not work[r][0] and work[r][1]:
                return work[r][2]
    for r in active:
        if not work[r][0] and work[r][1]:
            return work[r][2]
    return None


def check_certificate(rows, combo):
    total, parity = {}, 0
    for r, c in combo.items():
        row, odd, _ = rows[r]
        for j, a in row.items():
            total[j] = total.get(j, 0) + c * a
        parity += c * odd
    return all(v == 0 for v in total.values()) and parity % 2 == 1


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('patterns', type=Path, nargs='+')
    parser.add_argument('--show', action='store_true', help='print the certificate relations')
    args = parser.parse_args()
    for path in args.patterns:
        data = json.loads(path.read_text())
        index, rows, direct = relations(data['p'], data['sets'])
        two = sum(odd for _, odd, _ in rows)
        head = f"{path.name}: p={data['p']} variables={len(index)} relations={len(rows)} (two-path {two})"
        if direct:
            print(head, 'DIRECT', direct[0])
            continue
        combo = obstruction(rows)
        if combo is None:
            print(head, 'solvable (inconclusive)')
            continue
        assert check_certificate(rows, combo)
        odd = sum(rows[r][1] for r, c in combo.items() if c % 2)
        print(head, f'UNSOLVABLE: certificate uses {len(combo)} relations, max |coefficient| '
              f'{max(map(abs, combo.values()))}, {odd} odd two-path terms')
        if args.show:
            for r, c in sorted(combo.items(), key=lambda x: rows[x[0]][2]):
                print('   ', c, rows[r][2])


if __name__ == '__main__':
    main()
