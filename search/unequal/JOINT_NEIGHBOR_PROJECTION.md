# Neighborhood sums together with projected degree classes

[This extension](joint_neighbor_projection.py) joins the
[neighborhood](joint_neighbors.py) and [projection](JOINT_QUOTIENT.md)
data without introducing any further coordinates. It works for real
and complex events of any positive probabilities. It uses no rank cutoff.

Use `joint_neighbor_projection.apply(s, mode)` after the basic joint
families, with `mode="full"` or `mode="side"` as in the other degree
tests. Set `quotient=True` only after `joint_quotient.apply(s, mode)`.
For larger degree ranges one can set `threshold=4`, for example, to
group each degree by whether it is at least four. This leaves at most
four classes per source context and hence blocks of order at most 28.

## Vectors

Use physical context labels as in the population tests. A class $U$
specifies a source context $A$ and the two degrees, possibly coarsened.
Define
$$
F_U=\sum_{i\in U}f_i,\qquad
N_Y(U)=\sum_{i\in U}\sum_{j\in Y,\ j\sim i} f_j .
$$
Here $Y\ne A$ and repeated neighbors are counted with multiplicity.
Write $X$ for the projection onto context $X$ and take real products
after projection. All the new blocks are 100 times Grams averaged
over size-preserving permutations.

Choose one or two target contexts $D$. Omit the last class of each
source in the following lists. The columns are

* $\psi$ and all $F_U$,
* $N_Y(U)$ whenever the source of $U$ is outside $D$,
* $XF_U$ whenever $X\in D$ and the source of $U$ is outside $D$.

With the quotient option also include $XF_U$ for sources in $D$
other than $X$. Use one representative for each multiset of target
sizes. A block with no projected or no neighborhood columns may be
omitted.

## Available products

The first two lists use the ordinary neighborhood Gram. For a single
projected column $XF_U$ against $F_V$, the product is the ordinary
one when $V$ belongs to $X$. For every other class or neighborhood
column the two roots both lie outside $X$. Thus the local projected
pair data supply the projection of the first mark onto $X$, as well
as every relevant neighbor sum of the second mark. In particular,
if $Y$ contains the first mark and the two marks are adjacent, that
mark belongs in the second neighbor sum. This is why the restriction
on sources of neighborhood columns is needed.

For repeated roots $i$ the inner product of $Xf_i$ with $f_i$ is
$\|Xf_i\|^2$. Against the $X$-neighbor sum it is $p_i$ because
$Xf_i$ is supported on those neighbors. Against the other neighbor
sum it is zero by triangle freedom. Its product with the state is
$p_i$. Use the actual root count $a$ on this diagonal, $a(a-1)$
for distinct same-context marks and $ab$ for cross-context marks.

Products of two projections to the same target reduce to the case
of a single projection. Different targets and the same source use
the local projected marks on both sides, with the repeated-root term
zero by triangle freedom. For different targets and different sources,
only the quotient option needs both marks projected. There the three
mixed products of [the completed Gram](JOINT_QUOTIENT.md) suffice.
Restore the centering term $(\sum_{i\in U}t_i)(\sum_{j\in V}t_j)$
when using them, since the current vectors are uncentered.

## Control

`python3 -B -S control_neighbor_projection.py` compares each entry
with an independently formed vector product using the labelled
H33 Gram and its two splits. It tests both modes, with and without
the quotient and with and without threshold four. The two splits
exercise 26,959 entries in total. Unsplit H33 has only one class per
source, so no additional matrix remains after the omission.
