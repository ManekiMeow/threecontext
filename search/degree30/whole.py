"""Global exchangeable relaxation for a maximal completion of a GHZ support."""

from math import comb

import budget
import coupled
import d19
import fan
import marginals
import twice
import variance19
from model import Form, total
from projections import Projected

DEGREES = sorted(
    (a, b)
    for a in range(1, 8)
    for b in range(1, 8)
    if a + b <= 9 and (min(a, b) > 1 or max(a, b) >= 5)
)


class Whole(Projected):
    def __init__(self, paired=False):
        super().__init__()
        self.paired = paired
        self.mode = "focus"
        self.split_rows = {}

    def possible(self, c, edge, n, d, e):
        if c[1] == 0:
            if sum(min(x) == 1 for x in (d, e)) == 2:
                return False
            for b, z in [(n[1], n[2]), (n[2], n[1])]:
                if bool(b[0]) != bool(z[1]) or bool(b[1]) != bool(z[0]):
                    return False
                if sum(b) < 3:
                    return False
                m = z[2]
                u = 10 - sum(b)
                if m and m + int(m > 1) > u:
                    return False
                if min(b[0] + b[2], b[1] + b[2]) == 1 and max(b[0] + b[2], b[1] + b[2]) <= 2:
                    return False
                if b == (0, 0, b[2]):
                    return False
            for t, v in ((d, e), (e, d)):
                if min(t) == 1 and (min(v) < 3 or max(v) > 5):
                    return False
        else:
            if edge:
                if d[0] == e[0] == 1:
                    return False
                for u, v in [(d, e), (e, d)]:
                    if u[0] == 1 and not (v[0] in [2, 3] and 3 <= v[1] <= 5 and v[0] + v[1] <= 7):
                        return False
                    if u == (2, 7) and v[1] != 2:
                        return False
                    if u[0] == 1 and v[1] != 10 - u[1]:
                        return False
            else:
                if not n[2][2]:
                    return False
                m = n[2][2]
                if m + int(m > 1) > 10 - max(d[0], e[0]):
                    return False
        if min(d) == min(e) == 1:
            return False
        if all(sorted(x) == [2, 7] for x in [d, e]):
            return False
        return not any(min(u) == 1 and sorted(v) == [2, 7] for u, v in [(d, e), (e, d)])

    def profile(self, c, edges, n):
        if (c, edges, n) in self.pairs:
            return Projected.profile(self, c, edges, n)
        d, e = [
            tuple(
                k[i] + k[2] + int(bool(edges) and c[1 - i] == a)
                for a, k in enumerate(n)
                if c[i] != a
            )
            for i in [0, 1]
        ]
        if not self.possible(c, edges, n, d, e):
            return Form(), [[Form()] * 3] * 3, []
        r, g, l = Projected.profile(self, c, edges, n)
        if not r:
            return r, g, l
        if not c[1]:
            if any(min(k[0], k[1]) == 0 for k in n[1:]):
                self.pos.append(16 * r - 9 * g[1][1] - 9 * g[2][2])
            for a, b in [(1, 2), (2, 1)]:
                m = n[a][2]
                if not m:
                    continue
                u = 10 - sum(n[b])
                if u >= 8:
                    continue
                high = sum(comb(u, k) for k in range(3, u + 1))
                need = max(0, m - high)
                if need:
                    j = 3 + l.index((a, 3))
                    deficit = 10 * m * r - 9 * g[j][j]
                    self.pos.append(
                        15 * deficit - 10 * need * r if u != 1 else 25 * deficit - 160 * r
                    )
        for i, typ in enumerate((d, e), 1):
            a, b = sorted(typ)
            if a == 1:
                self.pos.append(2 * r - 5 * g[i][i])
            if a == 2:
                p, q = {2: (5, 6), 3: (12, 13), 7: (1, 2)}.get(b, (14, 15))
                self.pos.append(10 * p * r - 9 * q * g[i][i])
        return r, g, l

    def bucket(self, dest, k):
        # For paths returning to the first context distinguish those
        # whose middle event has exactly two contacts back there.
        if dest:
            return 1
        return 3 if self.paired and k != 2 else 2

    def edge_totals(self, dest, d, mask):
        table = Projected.edge_totals(self, dest, d, mask)
        if mask == 1:
            return table
        out = {}
        for k, row in table.items():
            key = self.bucket(dest, k)
            new = out.setdefault(key, [Form() for _ in range(7)])
            for v, z in zip(new, row):
                v.add(z)
        return out

    def split(self, vals, keys, label):
        dest, n = label
        if dest == 0:
            keys = [i for i in keys if i >= 2]
        else:
            keys = [i for i in keys if i <= 10 - n[1][0]]
        if not keys:
            self.eq.extend(vals)
            return
        if len(keys) == 1:
            parts = [(keys[0], vals)]
        else:
            parts = list(Projected.split(self, vals, keys, label))
        self.split_rows[label] = dict(parts)
        yield from parts

    def grouped(self, d):
        Projected.grouped(self, d)
        for dest in [0, 1]:
            g = self.blocks[dest - 2]
            cols = {}
            for i, p in enumerate(self.rows(dest, d)):
                name = p.edges, tuple(a[2] for a in p.counts)

                cols.setdefault(name, []).append(i + 6)
            ids = [[i] for i in range(1, 6)] + list(cols.values())
            self.blocks[dest - 2] = [
                [total(g[i][j] for i in l for j in r) for l in ids] for r in ids
            ]

    def build(self, degrees=DEGREES):
        D, min_edges = degrees, 84
        super().build(D, min_edges)
        low = total(p.r for p in self.rows(0) if min(p.degree()) < 3)
        self.pos.append(30 * low - self.one)
        self.pos.append(5 * self.one - 10 * low)
        self.pos.append(3 * self.one - 10 * total(p.r for p in self.rows(0) if p.degree()[0] <= 2))
        self.pos.append(20 * total(p.r for p in self.rows(0) if p.degree()[0] >= 4) - self.one)
        self.pos.append(
            self.one
            - 30 * total(p.r for p in self.rows(0) if max(p.degree()) == 7 or min(p.degree()) == 1)
        )
        far = Form()
        needs = Form()
        cap = Form()
        for d in D:
            rows = list(self.rows(0, d))
            if not rows:
                continue
            pairs = [p for p in rows if not sum(u[2] for u in p.counts)]
            r = total(p.r for p in rows)
            x = total(p.g[1][1] for p in rows)
            self.pos.append(10 * r - 9 * x - 9 * total(p.g[2][2] for p in pairs))
            far.add(total(p.r for p in pairs))
            if d[1] <= 2:
                cap.add(r, comb(d[0], 2))
            for p in rows:
                m = p.counts[1][2]
                u = 10 - sum(p.counts[2])
                if m:
                    high = sum(comb(u, k) for k in range(3, u + 1))
                    needs.add(p.r, max(0, m - high))
        self.pos.append(self.one - 9 * far)
        self.pos.append(10 * cap - 45 * needs)
        budget.apply(self)


def problem(
    *,
    paired=False,
    dimension19=False,
    angles=True,
    classes=False,
    walks=False,
    products=False,
    spectra=False,
    joint=False,
    involution=False,
    negative_window=None,
    q_window=None,
):
    """One model covering every ordered degree, including both low degrees."""
    if q_window is not None:
        if not dimension19 or negative_window is not None or involution:
            raise ValueError("A Q window requires dimension 19 and no other spectral restriction")
        spectra = True
    if negative_window is not None:
        if involution:
            raise ValueError("Use the fixed model for the involution certificate")
        import extremes

        extremes.bounds(negative_window)
        spectra = True
    spectra = spectra or joint
    if involution:
        import rank_two

        dimension19 = True  # Corollary 3.48ag, on the span
    products = products or spectra or involution
    s = Whole(paired)
    s.build()
    twice.apply(s)
    if paired:
        marginals.anchor(s)
        marginals.rectangles(s)
    marginals.capacity(s)
    marginals.counts(s)
    if angles:
        d19.apply(s, dimension19=dimension19, enhanced=True)
        probability_cap = rank_two.cap if involution else d19.cap
        variance19.apply(s, enhanced=True, cap=probability_cap)
        coupled.apply(s, dim=dimension19, cap=probability_cap)
        if walks or products:
            from walks import apply as add_walks

            add_walks(s, dimension19)
        if products:
            import adjacent_mass
            import curvature
            import edge_commutator
            import rootwords

            curvature.apply(s)
            adjacent_mass.apply(s)
            entry = rootwords.apply(s, dim=dimension19)
            if involution:
                rank_two.words(s, entry)
            if spectra:
                import angle_line
                import angle_measures
                import sign_kernel

                sign_kernel.apply(
                    s, entry, dim=dimension19, window=negative_window, q_window=q_window
                )
                angle_measures.apply(s, entry, dim=dimension19)
                angle_line.apply(s, dim=dimension19)
                if dimension19:
                    sign_kernel.tangents(s)
            edge_tables = {} if joint else None
            G, N = edge_commutator.apply(s, edge_tables=edge_tables)
            rootwords.link(s, entry, G, N)
            if joint:
                import incidence
                import incidence_projection
                import pair_charge
                import signed_angles
                import signed_paths

                aux = incidence.apply(s, G, N)
                incidence_projection.apply(s, G, N, aux, entry)
                pair_charge.apply(s, G, N, edge_tables)
                signed_angles.apply(s, entry, dim=dimension19)
                signed_paths.apply(s, G, N, dim=dimension19)
                pair_charge.link_sign(s, edge_tables)
    elif walks or products:
        raise ValueError("The path cuts require the angle layer")
    elif dimension19:
        raise ValueError("The dimension-19 option requires the angle layer")
    fan.apply(s, gram=classes)
    if involution:
        rank_two.apply(s)
    if spectra:
        import fifth_pair
        import four_values
        import joint_fourth
        import marked_cap

        if dimension19:
            four_values.apply(s)
        else:
            four_values.marked(s)
        fifth_pair.apply(s, dim=dimension19)
        joint_fourth.apply(s, dim=dimension19)
        marked_cap.apply(s, dim=dimension19, joint=joint)
    return s
