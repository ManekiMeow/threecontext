"""Exact positive controls of unequal.build on labeled H33 realizations.

Run python3 -B -S control.py with assertions enabled. Supply only observed
profiles. This bypasses the size and minimality filters.
"""

from collections import defaultdict
from itertools import permutations

import unequal
from audit_h33 import Data, Named, View, h33, psd_rank, refined_h33
from audit_twice import Geometry
from model import key


def asymmetric_h33():
    """Equal-size line contexts with different degrees and split probabilities.

    Only line 9 of the two split lines contains the split point. Thus some
    local profiles occur in just one of the two physical orders with a given
    size triple. The split in each case uses a new orthogonal direction.
    """
    _, gram = h33()
    assert gram[0][9] and not gram[0][22]
    parts = {0: (1, 15), 9: (8, 8), 22: (4, 12)}
    labels = [(i, u) for i in range(33) for u in parts.get(i, (16,))]
    matrix = [
        [
            gram[i][j] * u * v if i != j else 16 * gram[i][i] * u * int(k == l)
            for l, (j, v) in enumerate(labels)
        ]
        for k, (i, u) in enumerate(labels)
    ]
    return (10, 13, 13), matrix


def observe(sizes, gram):
    """Use physical labels throughout the sample and sum weighted vectors directly."""
    named = Named(Data(sizes, gram))
    named.exchange()
    orders = defaultdict(list)
    records = set()
    for order in permutations(range(3)):
        v = View(named, order)
        v.observe()
        orders[v.context_sizes].append(order)
        for (_, dest), edges, n in v.pairs:
            records.add((v.context_sizes, dest, bool(edges), n))
    named.draw()
    assert len(named.values) == len(named.ids)
    return named, orders, records


def second_projections(data, orders, bank):
    """Direct Gram matrices for the second projections, in block creation order.

    Geometry.direct averages over the physical orders and over the root.
    Multiply its unit by the group order so these are sums over orders as
    in assignment(). Two projections require an extra factor L² throughout.
    """
    geometry = Geometry(
        data.G, [[0] * len(data.G) for _ in data.G], data.E, data.C, len(bank.aut) * data.one
    )
    assert geometry.L == data.L
    matrices = {}
    for sizes, view in bank.views.items():
        a, b, c = sizes
        physical = [tuple(data.C[i] for i in order) for order in orders[sizes]]
        for d in sorted({p.degree() for p in view.rows(0)}):
            for dest in range(3):
                table = bank.views[a, c, b] if dest == 2 else view
                groups = {}
                for p in table.rows(int(dest != 0), d[::-1] if dest == 2 else d):
                    if dest:
                        group = bool(p.edges), p.counts[2][2]
                    else:
                        group = tuple(cell[2] for cell in p.counts[1:])
                    groups[group] = None
                matrices[sizes, d, dest] = geometry.direct(physical, d, dest, groups, False)
    return matrices


def assignment(named, orders, bank, matrices=None):
    """Scale all moments by the same positive integer to avoid any rounding.

    For a local order use the physical orders with those sizes. If a pair
    profile does not occur in a particular physical order it contributes
    zero. For global moments use the permutations preserving the named sizes.
    """
    assert bank.context_sizes == named.data.sizes
    assert set(orders[bank.context_sizes]) == set(bank.aut)
    assert all(len(group) == len(bank.aut) for group in orders.values())
    scale = named.data.L**2 if matrices is not None else 1
    values = {}
    partial = 0
    for label, i in bank.ids.items():
        if label[1] == "twice":
            sizes, _, d, (j, k) = label
            # Same-side keys name the leading vectors before projecting.
            if j < 5:
                j, k = j + 4, k + 4
            values[i] = matrices[sizes, d, 0][j][k]
            continue
        if label[0] == "moment":
            _, colours, edges, mark = label
            physical = [
                ("moment", *key(tuple(p[j] for j in colours), edges, mark, rename=False))
                for p in bank.aut
            ]
            assert all(name in named.ids for name in physical)
        else:
            sizes, *suffix = label
            physical = [(p, *suffix) for p in orders[sizes]]
            assert any(name in named.ids for name in physical), label
            if label[-1] == "r" and not all(name in named.ids for name in physical):
                partial += 1
        values[i] = scale * sum(
            named.values[named.ids[name]] for name in physical if name in named.ids
        )
    assert values[0] == scale * len(bank.aut) * named.data.one
    return values, partial


def check(sizes, gram, rank):
    named, orders, records = observe(sizes, gram)
    assert named.data.rank == rank
    _, base = check_model(named, orders, records, twice=False)
    start, extended = check_model(named, orders, records, twice=True)
    assert start == base < extended


def check_model(named, orders, records, twice):
    sizes = named.data.sizes
    bank = unequal.build(sizes, records=records, twice=twice, star=True)
    matrices = second_projections(named.data, orders, bank) if twice else None
    values, partial = assignment(named, orders, bank, matrices)
    if sizes == (10, 13, 13):
        assert partial, "Expected profiles in only one physical order"

    def evaluate(row):
        return sum(values[j] * c for j, c in row.items())

    for i, row in enumerate(bank.eq):
        assert evaluate(row) == 0, (sizes, "eq", i, evaluate(row))
    for i, row in enumerate(bank.pos):
        assert evaluate(row) >= 0, (sizes, "pos", i, evaluate(row))
    expected = list(matrices.values()) if twice else []
    start = len(bank.blocks) - len(expected)
    assert start >= 0
    entries = 0
    for i, block in enumerate(bank.blocks):
        matrix = [[evaluate(row) for row in line] for line in block]
        if i >= start:
            assert matrix == expected[i - start], (sizes, "second projection", i)
        try:
            psd_rank(matrix)
        except AssertionError as error:
            raise AssertionError((sizes, "block", i, len(block))) from error
        entries += len(block) ** 2
    print(
        sizes,
        "twice",
        twice,
        "rank",
        named.data.rank,
        "profiles",
        len(records),
        "variables",
        len(values),
        "eq",
        len(bank.eq),
        "pos",
        len(bank.pos),
        "PSD",
        len(bank.blocks),
        "entries",
        entries,
        flush=True,
    )
    return start, len(bank.blocks)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so all checks are active.")
    check(*h33(), 20)
    check(*asymmetric_h33(), 23)
    check(*refined_h33(), 38)
