# The other neighbour when a singleton has reverse degree two

**Proposition 3.116i (integer certificates).** Choose any maximal
triangle-free tripartite extension of a (10,10,10) support.
Let x in C see only b in B, and let b see exactly x,u in C.
Then, writing h=|N_A(x)|,

    2 ≤ |N_A(u)| ≤ min(4,h−2),     3 ≤ |N_B(u)| ≤ 5,
    |N_A(u)|+|N_B(u)| ≤ 8.

Thus u misses at least two of the A-neighbours of x, and at
h=5 the only possible side degrees at u are in {2,3}×{3,4,5}.
The result holds for real and complex rays in all dimensions.

## Proof

Use [Proposition 3.116g](52-leaf-four.md) and its notation.
Now 5≤h≤8. As there, b has A-neighbourhood P=A∖N_A(x)
and both its C-contacts are actual. Put m=|N_A(u)| and
r=|N_B(u)|−1. We still have

    2 ≤ m < h,    2 ≤ r ≤ 8−m.

Indeed A-neighbourhoods are distinct by Proposition 3.14 and
N_A(u)⊆N_A(x). The other bounds follow as in §1 of that proof.
Use the same six groups b,R,D,L,T,P of columns, now of sizes

    1, r, 9−r, m, h−m, 10−h.

All contact restrictions in §1 still hold, as do the mass bounds
of §2. Use exactly the projected Gram matrices and matching
equations of §§3–5 with these sizes. The bounds on all scalar
variables remain valid since each group has size at most seven.

To contradict the claim we have m=h−1, m≥5, r≥5 or m+r=8. Only for
(h,m,r)=(5,4,3) split by the number k of neighbours of the
singleton T in V=C∖{x,u}, as in the earlier case (4,3,3).
Again k lies between one and five, since that column sees x
and all three members of R and cannot see x alone in C.

For (h,m,r)=(7,4,4) use four count tests, as in
[Proposition 3.116h](54-four-four.md). Consider the groups
T,P,D,L in that order. At stage s0, s1, s2 or s3 assume every
column of the earlier groups sees exactly three rows in C∖{x},
and some column of the current group violates this. Its group
count of violations must be at least one. In the notation of
the column table a violation means j≠3 for T,P,D and j≠2
for L, since precisely L among these groups sees u. The last
stage s4 assumes no violations in any of the four groups.

Run the [checker](../search/degree30/verify_leaf_gap.py)
with the [integer data](../search/degree30/leaf_gap.json.gz).

    python -S search/degree30/verify_leaf_gap.py

The upper bound c₀+450∑|e_i| from the earlier proof is
strictly negative in every case.

| h | m | r | k or stage | Variables | Blocks | Upper bound |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2 | 5 | - | 3012 | 127 | -77958991400032514585184965 |
| 5 | 2 | 6 | - | 2950 | 127 | -99477984916843167136585213 |
| 5 | 3 | 5 | - | 3014 | 127 | -42173968258252616612440024 |
| 5 | 4 | 2 | - | 2733 | 125 | -5486884817007390854011815843 |
| 5 | 4 | 3 | 1 | 2733 | 125 | -19547033016285342651789810 |
| 5 | 4 | 3 | 2 | 2733 | 125 | -87344509527606136861330267 |
| 5 | 4 | 3 | 3 | 2733 | 125 | -99910058414040172057289647 |
| 5 | 4 | 3 | 4 | 2733 | 125 | -89947985798081654895270970 |
| 5 | 4 | 3 | 5 | 2733 | 125 | -97744999992948557634394630 |
| 5 | 4 | 4 | - | 2733 | 125 | -94550024137669909599306964 |
| 6 | 2 | 5 | - | 3012 | 127 | -99995128082560452507013672 |
| 6 | 2 | 6 | - | 2950 | 127 | -9477483219553561297818029201 |
| 6 | 3 | 5 | - | 3016 | 127 | -84219614174803792827928924 |
| 6 | 4 | 4 | - | 3014 | 127 | -99985873930990398451182458 |
| 6 | 5 | 2 | - | 2733 | 125 | -92634421489847810464914692 |
| 6 | 5 | 3 | - | 2733 | 125 | -9775610897959464594604352654 |
| 7 | 2 | 5 | - | 3012 | 127 | -99948983422955103958072023 |
| 7 | 2 | 6 | - | 2950 | 127 | -9652680786737903173444672455 |
| 7 | 3 | 5 | - | 3016 | 127 | -99997804141302920250980936 |
| 7 | 4 | 4 | s0 | 3016 | 127 | -99505639593071443516566826 |
| 7 | 4 | 4 | s1 | 3016 | 127 | -99998811500661322366165629 |
| 7 | 4 | 4 | s2 | 3016 | 127 | -98389234552091566141342431 |
| 7 | 4 | 4 | s3 | 3016 | 127 | -97182028011480645197739770 |
| 7 | 4 | 4 | s4 | 3016 | 127 | -99983978390699893782901138 |
| 7 | 5 | 2 | - | 3014 | 127 | -99997462999471485738417813 |
| 7 | 5 | 3 | - | 3014 | 127 | -68196077566084033480458303 |
| 7 | 6 | 2 | - | 2733 | 125 | -8895781510208260345290563682 |
| 8 | 2 | 5 | - | 2970 | 127 | -9891904274873306334407295595 |
| 8 | 2 | 6 | - | 2910 | 127 | -9799749260257889023672358874 |
| 8 | 3 | 5 | - | 2974 | 127 | -99998930994446699593758481 |
| 8 | 4 | 4 | - | 2974 | 127 | -52085310219879245095163507 |
| 8 | 5 | 2 | - | 2974 | 127 | -68490241501053483067974925 |
| 8 | 5 | 3 | - | 2974 | 127 | -93083831562901808073434515 |
| 8 | 6 | 2 | - | 2972 | 127 | -87691215792606076222857884 |

This proves all the bounds. ∎

Numerical discovery used the methods in Proposition 3.116g,
including variants with a unit diagonal relaxation. For some
cases a few Gauss–Newton steps on the factors, square roots
of nonnegative multipliers and free equality multipliers
reduced the coefficient residual before rounding. Only the
integer checker is needed for verification.
