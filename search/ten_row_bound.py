"""Exact check of one fixed three-context inequality on published supports."""
from fractions import Fraction as Q
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def decode(s):
    """Decode a graph6 label with 30 vertices."""
    assert len(s) == 74 and s[0] == ']' and all(63 <= ord(c) <= 126 for c in s)
    bits = iter(''.join(f'{ord(c)-63:06b}' for c in s[1:]))
    return [(i, j) for j in range(30) for i in range(j) if next(bits) == '1']


def development():
    """One labelled benchmark, plus distinct graph6 labels (no quotient by isomorphism)."""
    yield 'best30_support', json.loads((ROOT / 'best30_support.json').read_text())['edges']
    pool = {}
    for path in sorted(ROOT.glob('overnight30_reviews/*/strongest_candidates.jsonl')):
        for line in path.read_text().splitlines():
            item = json.loads(line)
            pool[item['g6']] = item['graph_id']
    for item in json.loads((ROOT / 'overnight30_shared_seeds.json').read_text())['seeds']:
        pool.setdefault(item['g6'], item['family'])
    for items in json.loads((ROOT / 'overnight30_symmetry_seeds.json').read_text()).values():
        for item in items:
            pool.setdefault(item['graph6'], 'symmetry')
    for s, label in pool.items():
        yield label, decode(s)


def supports():
    """Deduplicate by unordered edge set on the fixed labels, keeping the first source."""
    seen = set()
    for name, edges in development():
        key = tuple(sorted(tuple(sorted(e)) for e in edges))
        if key not in seen:
            seen.add(key)
            yield 'development', name, key

    reviews = ROOT / 'overnight30_reviews'
    leader = json.loads((reviews / '2026-11-05T0225_leader/live_best_snapshot.json').read_text())
    key = tuple(sorted(decode(leader['g6'])))
    assert key == tuple(sorted(tuple(sorted(e)) for e in leader['edges']))
    if key not in seen:
        seen.add(key)
        yield 'leader', '097316a813a1e997f5f6', key

    for path in sorted(reviews.glob('*/selected_representatives.jsonl')):
        for line in path.read_text().splitlines():
            item = json.loads(line)
            key = tuple(sorted(decode(item['g6'])))
            if key not in seen:
                seen.add(key)
                yield 'additional', item['graph_id'], key


def solve(A):
    """Solve A x = 1 exactly. A singular principal block may be skipped."""
    m = len(A)
    rows = [line + [Q(1)] for line in A]
    for i in range(m):
        pivot = next((j for j in range(i, m) if rows[j][i]), None)
        if pivot is None:
            return None
        rows[pivot], rows[i] = rows[i], rows[pivot]
        t = rows[i][i]
        rows[i] = [x/t for x in rows[i]]
        for j in range(m):
            if i != j:
                t = rows[j][i]
                rows[j] = [x-t*y for x, y in zip(rows[j], rows[i])]
    v = [row[-1] for row in rows]
    assert all(sum(a*x for a, x in zip(row, v)) == 1 for row in A)
    return v


def coefficients(edges, omit_far=False, *, divisor=5, correction=None):
    """Collect all three inequalities before using the probability cap."""
    adj = [set() for _ in range(30)]
    for i, j in edges:
        assert 0 <= i < j < 30 and i//10 != j//10
        adj[i].add(j)
        adj[j].add(i)
    assert all(not adj[i].intersection(adj[j]) for i, j in edges)
    if correction is None:
        correction = [Q(0)]*30
    coef = [Q(0)]*30
    groups = [range(i, i+10) for i in (0,10,20)]
    for A in groups:
        side = {v: sorted(adj[v].intersection(A)) for v in range(30) if v not in A}
        assert all(side.values())
        W = {(i,j): sum((Q(1,len(side[v])) for v in adj[i] & adj[j]), Q(0))
             for i in A for j in A}
        M = {(i,j): W[i,j] + (3-W[j,j])/divisor
             + (Q(10-len(adj[j]),4) + correction[j] if i==j else 0)
             for i in A for j in A}
        for j in A:
            coef[j] += sum(M[i,j]**2 for i in A if not omit_far or W[i,j])
        for v, S in side.items():
            b = solve([[M[i,j] for i in S] for j in S])
            if b is not None:
                coef[v] -= 1/sum(x*x for x in b)
    return coef


def upper(coef):
    return sum(sum(sorted(coef[i:i+10])[1:]) for i in (0, 10, 20))/9


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O")
    groups = {}
    for category, label, edges in supports():
        bound = upper(coefficients(edges))
        groups.setdefault(category, []).append((bound, label))
    for category, count in [('development', 118), ('leader', 1), ('additional', 357)]:
        results = groups[category]
        worst, name = max(results)
        print(f'{category}: {len(results)} inputs. Largest bound {float(worst):.8f} on {name}.')
        assert len(results) == count and worst < -Q(1, 40)
