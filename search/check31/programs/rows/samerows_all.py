"""Are the rows that were compared in the reduced builds the rows of the final XYZ model? usage: samerows_all.py AREA"""
import sys, pickle, time
from math import gcd
from collections import Counter, defaultdict
sys.setrecursionlimit(100000); area = sys.argv[1]; HERE = "./"
F = pickle.load(open(HERE+"XYZ_plain.pkl", "rb")); pos = {n: i for i, n in enumerate(F["names"])}
def norm(row, eq):
    p = sorted((pos[N[i]], x) for i, x in row.items() if x)
    if not p: return None
    g = gcd(*(x for _, x in p)); g = -g if eq and p[0][1] < 0 else g
    return tuple((i, x//g) for i, x in p)
raw = lambda f: tuple(sorted((pos[N[i]], x) for i, x in f.items() if x))
stat = defaultdict(lambda: [0, 0, 0, Counter()])     # rows, zero rows, not in the final model, origins there
def check(tag, eq, ps, bl):
    global N
    N = {i: n for n, i in s.ids.items()}
    for kind, rows in (("E", eq), ("P", ps)):
        for r in rows:
            a = stat[tag, kind]; a[0] += 1; k = norm(r, kind == "E")
            if k is None: a[1] += 1
            elif k not in F[kind]: a[2] += 1
            else: a[3][F[kind][k][0]] += 1
    for b in bl:
        a = stat[tag, "G"]; a[0] += 1; k = hash(tuple(tuple(raw(x) for x in r) for r in b))
        if k not in F["G"]: a[2] += 1
        else: a[3][F["G"][k][0]] += 1
def step(tag, f, *a, **k):
    n = len(s.eq), len(s.pos), len(s.blocks); out = f(s, *a, **k)
    check(tag, s.eq[n[0]:], s.pos[n[1]:], s.blocks[n[2]:]); return out
sys.path.insert(0, HERE+area); sys.argv = ["x"]
if area == "triples":
    import feed, joint_five
    s, base = feed.model(joint_five.records("XYZ"))
    import joint_triples, joint_triples_cycles, joint_triples_stars, joint_triples_outside, joint_triples_amplitude, joint_triples_paths, joint_triples_private
    import review_joint_defect, review_joint_frame, review_joint_total, joint_defect_pair, joint_five_marks, joint_list_variance
    for m in (joint_triples, joint_triples_cycles, joint_triples_stars, joint_triples_outside, joint_triples_amplitude, joint_triples_paths, joint_triples_private,
              review_joint_defect, review_joint_frame, review_joint_total, joint_defect_pair, joint_list_variance): step(m.__name__, m.apply)
    step("joint_five_marks", joint_five_marks.apply, "XYZ")
elif area == "spectral":
    import witness, joint_five, unequal, joint_density, joint_spectral, joint_incidence, joint_frame, joint_angles, joint_limits
    s = unequal.build((10, 10, 11), joint_five.records("XYZ"), twice=True, star=True)
    joint_density.apply(s); step("joint_spectral.apply", joint_spectral.apply); step("rank_cut", joint_spectral.rank_cut); step("frame_cut", joint_spectral.frame_cut)
    joint_incidence.apply(s); step("pair_charge", joint_spectral.pair_charge); step("population_projections", joint_spectral.population_projections, "full")
    step("joint_frame", joint_frame.apply); step("joint_angles", joint_angles.apply); step("joint_limits", joint_limits.apply, sign_gap=False)
elif area == "swapped":
    import load, joint_five
    s = load.make(joint_five.records("XYZ"))
    for name, a, b in zip(("joint_swapped", "joint_incidence", "tt_high_residual"), s.marks, s.marks[1:]):
        check(name, s.eq[a["eq"]:b["eq"]], s.pos[a["pos"]:b["pos"]], s.blocks[a["blocks"]:b["blocks"]])
elif area == "floors":
    sys.path[:0] = ["../../../unequal", "../../../degree30"]
    import joint_five, unequal, joint_counts, joint_density, joint_middle, joint_spectral, joint_swapped, joint_incidence, joint_population, joint_covariance, joint_screen, joint_strength
    s = unequal.build((10, 10, 11), joint_five.records("XYZ"), twice=True, star=True); s.dedup = lambda: None
    step("joint_counts", joint_counts.apply, 3, 5)
    for m in (joint_density, joint_middle, joint_spectral, joint_swapped, joint_incidence): m.apply(s)
    for v in s.views.values(): v.blocks = []
    joint_population.apply(s, "full"); joint_covariance.apply(s, "full")
    step("joint_screen", joint_screen.apply, 3, 5); step("joint_strength.floors", joint_strength.floors); step("joint_strength.projected", joint_strength.projected, "full")
print(area, "coordinates", len(s.ids), "all names in the final model:", all(n in pos for n in s.ids))
for k, a in stat.items(): print("  ", *k, "rows", a[0], "zero", a[1], "NOT in the final model" if a[2] else "all in the final model", a[2], dict(a[3].most_common(4)))
