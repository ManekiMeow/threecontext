# At most 47 contacts between two tens

**Theorem.** Two positive tens in any three-context GHZ realization
have 30 to 47 edges between them, even in a triangle-free extension.
This holds for any third size and weights, in all dimensions over
the reals and complexes.

Use the [30-edge lower bound](TT_30.md) and [48-edge upper bound](UPPER_48.md).
At 48 edges repeat the latter's rational capacity test, leaving 65
sequences. Write each sequence as ten sorted digits.

The first averaged dual excludes both sides avoiding all four entries
of the first column below. Take the earliest such entry present as
the first side. The next four duals, one per line of the table, fix
this sequence and permit every opposite sequence except itself,
earlier first-column entries and its right-hand cell. Each gives a
contradiction by [the same averaging identities](UPPER_48.md).

| First side | Additional opposite sequences reserved for the last step |
|---|---|
| 4455555555 | 4445555556, 4444555566, 3555555555, 3455555556, 4444455666, 4444555557, 3445555566, 4444455567, 4444446666, 4444455558 |
| 3555555555 | 4445555556, 4444555566, 3455555556, 4444555557 |
| 4445555556 | 4444555566, 3455555556, 4444555557, 4444455666 |
| 4444555566 | none |

Test the four equal pairs and 18 listed pairs by [compact reflected flows](DENSE_COMPACT.md).
The new step samples one neighbor of each represented degree, keeping
the simple three-step path count as a flux moment. This avoids assigning
all common counts simultaneously. The coarse test excludes 17 pairs.
The five using the extra root label are the first and third equal
pairs, the first sequence against the third and fourth, and the
third against the fourth.

Run `python3 -B -S upper_47.py` for the [checker](upper_47.py) and
[27 integer certificates](upper_47.json.gz). The five Gram tests have
coordinate bound ten and the 22 reflected tests have bound 100.
The largest test has 44,879 variables. Optional regeneration uses
`--generate`.
