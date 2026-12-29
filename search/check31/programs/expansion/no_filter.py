"""E2, addendum: does joint_counts.cell_caps (row -r_p >= 0, i.e. type forbidden) remove a type?  And which list supplies occur."""
import sys
from collections import Counter
from itertools import permutations
R = "../../../unequal"
sys.path.insert(0, R); sys.dont_write_bytecode = True
import joint_five, joint_counts, joint_screen
from joint_catalog import marks
none = Counter(); used = Counter(); neg = 0
for case, hi in (("34", 4), ("XYZ", 5)):
    for rec in joint_five.records(case):
        o, dest, edge, n = rec
        colours = (0, dest)
        for side in range(3):
            for mask in (1, 2, 3):
                size = n[side][mask - 1]
                if not size:
                    continue
                for target in range(3):
                    if target == side:
                        continue
                    need = sum(1 for i, c in enumerate(colours) if c == target and mask & (1 << i))
                    free = o[target] - colours.count(target) - sum(k for bits, k in enumerate(n[target], 1) if bits & mask)
                    up = joint_counts.budget(o[side], size, need, free, 3, hi)
                    none[case] += up is None
                    used[case] += 1
        neg += any(joint_screen.budget(rec, x, bits, count, 3, hi) < 0 for x, bits, count in joint_screen.groups(rec))
print("cells looked at", dict(used), " insufficient supply (type forbidden) in joint_counts:", sum(none.values()), " in joint_screen:", neg)
# elementary far bound: d_B+d_C+h <= b+c-10 = 11 for an event of a ten -> d_B+h <= 8 for both targets when both degrees >= 3
for b, c in ((10, 11), (11, 10)):
    for i in range(3, 6):
        for j in range(3, 6):
            if i + j <= b + c - 11:
                h = min(5, b + c - 10 - i - j)
                assert h <= b - 2 - i
print("d_B+d_C+h <= 11 implies the row b-2-d_B >= h for all degree classes 3..5 of a ten")
one = Counter()
for rec in joint_five.records("XYZ"):
    if rec[1] == 0 and rec[0][0] == 10:
        k = sum(sorted(z[:2]) == [0, 1] for z in rec[3][1:])
        if k:
            (_, d), (_, e) = marks(rec)
            if rec[0] == (10, 10, 11):
                one[k, d, e, rec[3][1], rec[3][2]] += 1
print("one-step types in the order (10,10,11): (number of targets, degrees i, degrees j, (private i, private j, common) in B, in C)")
for k in sorted(one):
    if k[3][0] == 0:                   # list of i contained in the list of j on the B side
        print("  ", k)
