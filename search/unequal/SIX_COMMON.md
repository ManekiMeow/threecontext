# Exactly two common neighbors of a triple seen by an event of degree six

Use the hypotheses and notation of [the six from the eleven](SIX_FROM_ELEVEN.md).
Of the four remaining profiles, **only `2-122` and `2-222` survive
the following tests**. Thus exactly two rows in the eleven see all three
members of $Y$. Every $y_i$ has degree three towards $B$ and degree
three or four towards $A$, with at most one degree three towards $A$.

There is also a restriction in `2-122`. For its unique index with
$t_1=1$, put
$$
E_1=E\cap N_A(b_1),\qquad Z=(T\setminus Y)\cap N_T(b_1).
$$
Then $|E_1|=2$, $1\le |Z|\le2$, and no member of $Z$ sees $b_*$.
Thus $b_1$ has degree three towards $A$ and degree three or four towards
$T$. None of these necessary conditions asserts existence.

## Two small groups at the column opposite the singleton

In each profile with $t_1=1$, the only possible $A$-neighbors of $b_1$
are $D_1$ and $E$. Hence $e=|E_1|\ge2$. Also $k=|Z|\ge1$
since $b_1$ sees only $y_2,y_3$ in $Y$. Every member of $E_1$ has
its $T$-list in the $7-k$ positions outside $Y\cup Z$. Two distinct
lists of size at least three require at least four positions, so
$k\le3$. Equal lists here would allow a merger in the eleven,
contradicting [the thirty-event exclusion](../audit30/README.md).

1. First exclude $E_1=E$ with one certificate per profile. Use the same
   groups as in the previous test, adding the full contacts $E$ to $b_1$.
2. In each remaining choice of $e$, split $E$ into $E_1$ and $F=E\setminus
   E_1$. Exclude any $z\in Z$ seeing $b_*$ by marking just that one
   $z$ in $T\setminus Y$. It misses $x,D_1,E_1$, and also $F$ when
   $|E|=3$, since $b_*$ then sees all of $E$.
3. Group $Z$ itself with its exact size $k$. Its members see $b_1$,
   miss $b_*$, and miss $x,D_1,E_1$. Other members of $T\setminus Y$
   miss $b_1$. Crucially each missing contact from $Z$ to $b_*$ needs
   a common neighbor in $A$. It must lie in $F$. Thus when $|F|=1$ the
   entire group $Z$ sees that single member. No such complete contact
   is imposed when $|F|=2$.

| Profile | Size of $E$ | Values of $e$ in steps 2 and 3 | Excluded $k$ in step 3 |
| --- | ---: | --- | --- |
| 2-123 | 3 | 2 | 1, 2, 3 |
| 3-122 | 3 | 2 | 1, 2, 3 |
| 2-122 | 4 | 3 | 1, 2, 3 |
| 2-122 | 4 | 2 | 3 |

## Averages with unequal sizes

Steps 2 and 3 use the [grouped Gram test](SEVEN_SHADOW.md#verification)
with the simultaneous exchange of indices 2 and 3. For `2-123`
the sizes of $D_2,D_3$ are unequal. Before averaging, use the common
upper bound three on both sizes. All contact conditions are preserved
by the exchange. Increasing a size in the model only relaxes its
probability cap, adds a nonnegative amount to the top diagonal of
its trace test and relaxes the union inequalities. Neither of the two
groups is a singleton. The bound $9(p_{D_2}+p_{D_3})\le5$ gives
$18\,\overline p_{D_2}\le5$ after averaging. Step 1 uses the exact sizes
and only size-preserving permutations.

[The checker](six_common.py) verifies the
[seventeen certificates](six_common.json.gz) by integer arithmetic.
Run `python3 -B -S six_common.py` from this directory after the earlier
checks. Optional regeneration uses `python3 -B six_common.py --generate`.

## Further checks

Run `python3 -B -S audit_six.py`. The [second check](audit_six.py)
reconstructs the size ranges and the orbits of minimal witness covers,
then compares two arithmetic expansions on all 41 certificates. The
largest integer upper bounds for the two stages are respectively
$-958368677256272901$ and $-241669320128255971$. It also checks
the identifications of the 494,066 ordered pairs of allowed columns
using the [alternative reduction](audit_seven.py). This uses the
same contact matrices as the primary checks.
