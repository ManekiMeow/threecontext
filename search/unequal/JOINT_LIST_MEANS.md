# Small Gram matrices for the degree-weighted means

[Assembler](joint_list_means.py) · [Direct check](control_list_means.py)

The [degree-dependent list variance](JOINT_LIST_VARIANCE.md) uses
[quotient](JOINT_QUOTIENT.md) coordinates. A numerical proposal that
omits the quotient matrices can vary those coordinates with little
restriction. The following compressions preserve constraints on the
particular combinations that occur in the list means. They are
consequences of the complete quotient and add no variables.

Write $J=\psi\psi^*$, $E=I-J$, and $X$ for both a context and the
projection onto its span. For a full degree class $d$ of $X$ and a
different context $Y$ put
$$
F_{X,d}=10\sum_{i\in X_d} Ef_i,\qquad
W_{XY}=10\sum_{i\in X}(d_Y(i)-s)Ef_i.
$$
Both are in $X\cap\psi^\perp$. The first vectors sum to zero over the
classes of a fixed context. Consequently $W_{XY}$ is independent of
the shift $s$. In particular $s=3$ and $s=4$ describe the same vector.
The coefficients are formed before averaging over the physical orders.

## One root size

Fix physical order $A,B,C$. Take the real Gram of
$$
(I-A)W_{BA},\quad (I-A)W_{CA},\quad
\big(F_{A,d},BF_{A,d},CF_{A,d}\big)_{d}.
$$
Omit the last class of $A$ because its sum is minus the others.
The leading block is `joint_list_variance.correction`. The two
exterior vectors are orthogonal to each $F_{A,d}$. Their products
with $BF_{A,d},CF_{A,d}$ are exactly the mixed corrections used in
`joint_list_variance.cross_terms`. The lower block is the same-source
part of the full quotient. This bounds all the mixed corrections by
one Gram for each root size. The orders are 26 and 11 for $YZ$, or
26 and 23 for $XYZ$.

## All six directions

Take all 18 columns $ZW_{XY}$ where $X\ne Y$ and $Z$ is any of the
three projections. Let $M$ be their Gram and $D$ indicate equal target
contexts $Z$. Use
$$
M\succeq 0,\qquad (HD-20\mathbf1\mathbf1^\top)\circ M\succeq 0 .
$$
Here $H$ is the upper bound on $20(A+B+C-3J)$. The second inequality
uses the norm of the summation map on the direct sum of the three
reduced contexts. Both matrices are compressions of the
[complete quotient](JOINT_QUOTIENT.md#complete-gram-and-frame-tests).
In fact the weights used in the compression depend only on $X,Y$
and the degree of the class. Thus the compression commutes with
taking the same-target blocks.

For equal sources $X$, use all ordered pairs of marks in $X$.
After centering, the projected diagonal contributes
$10t_i-t_i^2$ in $X$, $10t_i q_Z(i)-t_i^2$ in a different context
$Z$ and also between these two projections. Between the two
non-source projections the diagonal is $-t_i^2$ by triangle freedom.
Multiply rooted averages by $|X|$ and distinct pair averages by
$|X|(|X|-1)$. For different sources $X,Y$ use the same three-by-three
array as in the full quotient. The three mixed products are already
summed over the two classes. All other terms use the marked pair
average multiplied by $|X||Y|$. Every entry is multiplied by both
degree weights before summation. The factors 10 in the definitions of
$F,W$ supply the Gram scale of 100.

## Controls

Run `python3 -B -S control_list_means.py` with assertions enabled.
Physical vectors and their projections reproduce all entries.
The formal complex input checks 1,040 identities only. On H33 and
both splits there are 2,611 entry comparisons and 13 integer PSD
checks. For these larger examples the generic frame cap is 60.

## Sensitivity to the missing Grams

Run `python3 -B probe_list_means.py YZ` and repeat with `XYZ`, with
NumPy, SciPy and Clarabel. The [probe](probe_list_means.py) varies
**all** mixed quotient coordinates of the two [old proposals](ROUND13.md#two-failed-proposals),
fixing every other coordinate. It minimizes the same additive diagonal
shift on both stratified Grams $V$. In the first five runs the extra
matrices, when present, must be PSD without a shift. Write $L$ for both
local tests, $Q$ for the Gram of 18 columns and $F$ for its frame test
divided by 20. The numbers use the scale of the Grams in this note.

| Constraints | YZ shift on V | XYZ shift on V |
|---|---:|---:|
| V | 5.1319 | 4.8704 |
| V, L | 5.6162 | 6.4997 |
| V, Q | 9.3902 | 11.0034 |
| V, Q, F | 9.4422 | 11.3125 |
| V, L, Q, F | 9.7405 | 11.7252 |

The Gram $Q$ accounts for most of the change in both cases. This suggests
a small numerical substitute for part of the complete quotient. The
script also reports separate diagnostics with a common shift on **all**
included matrices. In those runs $R$ denotes the
[nonedge blocks](JOINT_LIST_COUPLING.md#a-one-coordinate-example-and-a-repair).
With $R$ alone the shifts were 0.0570 and 0.0414. With $R,Q$ they were
0.1130 and 0.0858. The nonedge tests themselves already fail at fixed
pair data, so imposing them without shift can make a comparison on $V$
meaningless.

These are floating-point diagnostics with several errors frozen in
place. Clarabel 0.11.1 returned `Solved` or `AlmostSolved` on these
runs. They supply no lower bound for the SDP when all variables change.
Use `--means` for all four extra blocks in a directional proposal or
its replay. The proposal-only flag `--resolve` separately retains $R$.

## Which tests must be coupled?

Keep all coordinates other than the mixed quotient fixed. Denote by $K$
the two [ten-column list frame matrices](JOINT_LIST_FRAMES.md), by $B$
the [degree-sensitive test](JOINT_LIST_BALANCE.md), and by $V,L,Q,F$
the groups above. The rank below is the dimension of possible changes
of matrix entries under **unrestricted** changes of the mixed products.
It includes both root sizes in each row.

| Matrices | YZ | XYZ |
|---|---:|---:|
| $B$ | 0 | 0 |
| $V$ or $V,L$ | 37 | 45 |
| $K$ | 5 | 5 |
| $V,K$ | 42 | 50 |
| $Q$ or $Q,F,K$ | 19 | 19 |
| $V,Q$ or $V,L,Q,F,K$ | 45 | 53 |

Thus $V$ and $K$ alone allow independent changes. Their joint image
is a subspace of the product of their individual images with the
same dimension as that product. This makes their joint minimum common
shift the larger of the separate minima whenever these exist. In
contrast, $Q$ sees all five directions used by $K$ and shares
$11$ directions with $V$, by the dimension of the intersection of
row spaces. It can couple the two families. These rank statements do
not imply that any of the PSD tests can be removed.

The [rational check](audit_list_means.py) uses the directional profile
catalogue and just the incidence and quotient data. Run
`python3 -B -S audit_list_means.py YZ` and repeat with `XYZ`.
It also checks absence of mixed coefficients in the six-column
compression of $K$ and prints one scalar on each of $K,B$. The
[SDP probe](probe_list_means.py) includes $K/400$ in additional
common-shift comparisons. Both scripts accept `--file PATH` for
a different saved point of the same case.

The [integer cuts](JOINT_LIST_CUT.md) give exact lower bounds on the
joint shift and on how far ordinary moments must move at the two saved
points, with the mixed products unrestricted.
