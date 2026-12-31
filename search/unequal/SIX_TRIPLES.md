# Remaining local distributions for a six into the eleven

[Generator and checker](six_triples.py) · [25 certificates](six_triples.json.gz) · [Reconstruction](audit_triples.py)

Use the [omission masks and role counts](SIX_ROLES.md) in a
positive $(10,10,11)$ realization over either field, in any dimension,
in a maximal triangle-free extension with all directed degrees at
least three. Let $x$ in a ten $A$ see six of the eleven and let $Y$
be its three neighbors in the opposite ten $T$.

The original 179 distributions lose 26 by the [first reduction](SIX_ROLES.md),
19 by the [common-neighbor and degree bounds](SIX_TWINS.md), and 11
by [incomparability](SIX_INCOMPARABLE.md). The same grouped system
as in the first reduction excludes another 25 distributions among
the other six omission patterns.

| Omissions of $Y$ | Before | Excluded here | Only $x$ sees all $Y$ | A second row sees all $Y$ |
| --- | ---: | ---: | ---: | ---: |
| 1, 2, 12 | 7 | 2 | 1 | 4 |
| 1, 6, 10 | 15 | 4 | 5 | 6 |
| 1, 6, 24 | 12 | 1 | 4 | 7 |
| 3, 5, 6 | 19 | 11 | 7 | 1 |
| 3, 5, 10 | 35 | 6 | 18 | 11 |
| 3, 5, 24 | 35 | 1 | 17 | 17 |
| **Total** | **123** | **25** | **52** | **46** |

These 98 distributions give necessary conditions. They are counts
of roles only. They neither specify full graphs nor assert feasibility
of any relaxation. In particular a six from the same source between
the tens would have to see all of $Y$ by
[the companion argument](SIX_TWO_COMPANIONS.md#sixes-from-the-same-ten),
leaving only the last column for this combination.

Use the same [grouping, prespecified contacts, Gram conditions and
residual bound](SIX_ROLES.md#grouped-projection-test) without any
additional inequalities. The certificate keys encode every count
by mask. The independent program checks inclusion in the preceding
123, reconstructs all 25 grouped systems, checks 299,575 ordered
column pairs and compares two integer expansions. The largest upper
bound including residuals is $-16035599784132128$.

```sh
python3 -B -S six_triples.py
python3 -B -S audit_triples.py
```

For later tests, `six_triples.remaining()` yields the omission masks,
role counts and allowed subsets of the five positions for each
remaining distribution.
