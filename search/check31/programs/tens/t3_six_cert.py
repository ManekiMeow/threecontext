"""the six graphs with equality in the reflection bound: the same exact dual as t3_two_cert.py (no equality analysis needed)"""
import json
import t3_two_cert as t
L = {'cubic 1': "19 73 98 164 208 262 296 532 648 769", 'cubic 2': "41 50 84 131 152 262 352 584 644 769", 'quartic 1': "29 43 198 294 368 401 581 658 680 840", 'quartic 2': "147 204 226 282 308 325 519 553 600 928", 'quartic 3': "15 170 212 281 338 420 562 588 609 897", 'quartic 4': "15 83 180 293 408 450 562 616 649 836"}
out = {}
for k, s in L.items():
    H = t.graph(s); sets = t.maximal(H); st, val, z, pos, off = t.solve(H, sets)
    try: b, c = t.check(H, sets, z, pos, off); out[k] = {'rows': s, **c}
    except AssertionError as e: b = 'rounding failed %s' % e
    print(k, 'sets', len(sets), st, 't', val, 'exact largest bracket', b, flush=True)
json.dump(out, open('t3_six_cert.json', 'w'))
