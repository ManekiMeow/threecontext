# No six starts in the eleven

[Integer replay](six_origin.py) · [Four certificates](six_origin.json.gz) · [Independent check](audit_origin.py)

**Theorem.** In a positive $(10,10,11)$ realization over either
field in any dimension, take a triangle-free extension in which
every directed degree is at least three. Every event in the eleven
has at most five neighbors in each ten.

Hence in a maximal extension satisfying this hypothesis,
[Theorem 1.19](../../RESULTS.md) and the [upper bound of six](SEVEN_SHADOW.md)
force a six starting in one of the tens. At most one six can go
[between the tens](SIX_INTO_TENS.md), counting both directions
together. Any others must point into the eleven. The restriction
on the minimum degree remains essential to this proof.

## What is left after matching

It suffices to prove the theorem for maximal extensions, since
adding contacts preserves the lower bounds. Suppose $x$ in the
eleven $A$ sees six positions $W$ in a ten $B$. Use the
[companion partition](SIX_COMPANION.md). In the other ten $T$,
write $Y=N_T(x)=\{y_1,y_2,y_3\}$ and $R=T\setminus Y$. The
remaining positions of $B$ are $b_1,b_2,b_3,b_*$. Each $y_i$ sees
precisely the three of these other than $b_i$.

* In $A$ there are $x$, a companion $c$ seeing all of $Y$, three
  pairs $D_i$ seeing just $y_i$ in $Y$ and just $b_i$ outside $W$,
  and three events $E$ missing $Y$ and seeing $b_*$.
* Write $K=N_T(c)\setminus Y$, $H=W\setminus N_B(c)$,
  $J=N_T(b_*)\setminus Y$. Then $J\cap K=\varnothing$ and
  $(k,h)=(|K|,|H|)$ is $(1,2),(2,3)$ or $(1,3)$.
* The [seven-event test](SEVEN_LABELS.md) gives $|J|\le1$.
  The [coverage](SIX_EMPTY.md) and [matching](SIX_MATCHING.md)
  proofs give $|J|=1$ and a labeling $E=\{e_1,e_2,e_3\}$ with
  each $b_i$ seeing $e_i$. Each $b_i$ sees at most two members
  of $E$ by the [four-position bound](SIX_COMPANION.md#the-four-positions-missed-by-the-six).

Use all the [specified contacts](SIX_MATCHING.md#lists-and-contacts)
of the matching test with $|J|=1$. In particular the single event of
$J$ misses $c,E$. If $k=1$ the sole member of $K$ sees all of $H$.
No symmetry of the physical configuration is assumed.

## Two missing contacts or a cycle

For $(k,h)=(1,2)$ and $(2,3)$ keep just the matching on the three
positions. For $(1,3)$ draw the arrow $i\to j$ for $i\ne j$ if
$b_i$ sees $e_j$. There is at most one arrow out of each index.

1. If some unordered pair has neither arrow, take it to be $2,3$.
   Prescribe those two absences and leave the other four possible
   arrows free.
2. Otherwise all three pairs have an arrow. There are exactly three
   arrows, one out of each index, giving a directed cycle. Equivalently
   the three lists in $E$ are the three different two-element subsets.
   Relabel $E$ independently to write the lists as
   $\{e_1,e_2\},\{e_1,e_3\},\{e_2,e_3\}$. This test uses these
   **exact lists** and drops the previous labeling of the matching.

The cycle alone is excluded by the [grouped projection inequalities](SEVEN_SHADOW.md#verification).
For the other three tests add the [projected simplex conditions](SEVEN_LABELS.md#weighted-energies)
on the seven events in $R$, split into $K,J,R\setminus(K\cup J)$.
Use the following bounds on $|N_T(v)\cap R|$ for each individual
member of a partner group. The line at $x$ is orthogonal to all seven.

| Partner | Lower | Upper | Justification |
| --- | ---: | ---: | --- |
| $c$ | $k$ | $k$ | definition of $K$ |
| each member of $D_i$ | 2 | 3 | [list bound](SIX_RIM.md#a-bound-for-each-of-the-other-nine-rows-of-the-eleven) |
| each $e_i$ | 3 | 5 | misses $Y$ |
| $b_i$ | 1 | 3 | two neighbors in $Y$ |
| $b_*$ | 1 | 1 | matching proof |
| each member of $W$ | 3 | 5 | misses $Y$ |

Here the upper bound five into $T$ follows from the earlier
[uniqueness result for a six into a ten](SIX_INTO_TENS.md), since
$x$ already accounts for one. The argument does not require the
[separate exclusion of simultaneous sixes from and into the eleven](SIX_MEET.md)
or a result from a large joint solve.

## Verification

Average over the simultaneous permutations of the three indices
on $Y,D_i,b_i$ and the permutations of $E$ preserving the marked
entries. In the first three tests the labels in $E$ follow the
matching, with index 1 fixed when the two absences are marked.
Use the same orbit sums and differences under the exchange of
indices 2 and 3 as in the seven-event test. The additional coordinates
are bounded by six and the integer residual uses bound ten.

| Case | Base column pairs checked | Integer upper bound |
| --- | ---: | ---: |
| $(1,2)$ | 31,684 | $-22520032858714634$ |
| $(2,3)$ | 31,684 | $-149464704576445448$ |
| $(1,3)$ with two absences | 30,276 | $-129416166838668015$ |
| $(1,3)$ cycle | 29,584 | $-17763736963215131704$ |

Run `python3 -B -S six_origin.py` and `python3 -B -S audit_origin.py`.
The latter verifies the split on the 27 possibilities for three
lists containing the matching, reconstructs the contacts from
individual events, checks 123,228 ordered column pairs and 1,667
added matrix entries and compares two integer expansions. All four
upper bounds are negative. Optional proposal regeneration uses
`python3 -B six_origin.py --generate`.

The last three steps after the seven-event test use 6, 9 and 4
certificates respectively. To replay their arithmetic and the
independent reconstructions together, run

```sh
for step in empty matching origin
do
    python3 -B -S "six_${step}.py" && python3 -B -S "audit_${step}.py" || exit 1
done
```

## Consequence for incomplete extensions

Even before maximal completion, under the same minimum degree
hypothesis every $x$ in the eleven satisfies
$$
 |N_B(N_T(x))|\ge5
$$
in both orders of the tens. Otherwise join $x$ to every member
of $B$ outside this union. There is no triangle and $x$ now has
degree at least six towards $B$, contradicting the theorem.
