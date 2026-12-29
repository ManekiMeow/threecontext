# Both pairs of a two-edge path have witnesses

**Theorem 3.93ac (integer certificates).** Suppose C has rows d,e with
neighbourhoods {1,2},{2,3} in B, respectively, in a (10,10,10)
realization. **No other row sees either pair in full.** Thus
every other row w shares an actual A-neighbour with at least
one column of {1,2} and with at least one of {2,3}. The same
column 2 may serve twice. This holds in every dimension over
ℝ or ℂ, including in any triangle-free extension with these
neighbourhoods.

For the witness conclusion, retain the actual edges and just the
two pairs at d,e. If w has no such witness to one of the pairs,
add both contacts at w. This preserves triangle freedom and
contradicts the first assertion. In fact the two displayed pairs
at d,e must already be actual by Proposition 3.83 and Theorem
3.93w. Indeed removing any added edge of either pair would leave a
singleton and a degree-two row, forbidden by 3.93w. Consequently there are actual paths d–B–A–w and e–B–A–w.
This argument gives no quantitative lower bound on both projected
overlaps simultaneously for the last possible exceptional row.

## 1. Local profiles

Use the [two-edge witness bounds](50-path-cover.md). Assume
there is an exception w, seeing {1,2} after reversal if needed.
With the same contact codes 1,2,4, the first three rows have
codes 3,6,3. Each remaining row has code in {0,1,2,4,5}. Select
five of these rows with nonzero code if possible. Otherwise
select all remaining rows with nonzero code, so all three
columns U={1,2,3} have their C-neighbourhoods displayed. These
are 126 unordered contact multisets of length zero to five.
No assumption is made on the intersections at other B-columns.

In 102 cases take the [forest matrix](37-forest.md) on displayed
rows I and columns U, with the additional sum of unlisted neighbours
at w as in the two-edge witness proof. In 11 more cases give each
displayed row outside d,e such a sum. Inner products between the
additional sums are left free. Each sum has the same rules as at
w, including its row equation. Include the two row equations at
d,e and, when all contacts are displayed, the three column equations.
The integer data verify positive definiteness by leading minors and
the usual trace identity with a positive multiple of D, contradicting
D≤0. These are tests S and M in the checker.

The remaining 13 cases, all with the three columns closed, are

    5, 45, 55, 145, 155, 245, 255, 455, 555, 1245, 1255, 2255, 2455.

Here test V below uses the forest matrix G with no extra sums.
In 55 call the two additional rows u,v. Check three cases.

1. Row u has at least five B-neighbours.
2. Rows u and w have no common B-neighbour outside U.
3. Both u,v have at most four B-neighbours, and each shares a
   B-neighbour outside U with w.

The first two tests also cover v by interchanging the two names.

## 2. A projected variance bound

Use the notation and scaling of the forest proof. Set W=C∖I,
r=|W|, F=∑_{i in W} f_i, and write

    V_i=2(Π_A+Π_B)f_i−f_i,      m=(∑_{i in W} V_i)/r,
    Δ=r|F|²−|rm|²=r∑_{i in W}|V_i−m|²=−D ≥ 0.

Use also the corresponding variance bound in B for B∖U.
For each z in X=A or B, write L_z for its ray projector,
k_z for the number of neighbours of z in W and

    Q_z=r L_z(F−k_z m).

For i adjacent to z, triangle freedom gives L_z V_i=L_z f_i.
The sum of L_z(V_i−m) over the neighbours in W is thus Q_z/r.
The sum over the non-neighbours is −Q_z/r. In particular
Q_z=0 when k_z=0 or r. Cauchy on the two sums and orthogonality
within X now give

    ∑_{z in X, 0<k_z<r} |Q_z|²/(k_z(r−k_z)) ≤ Δ.

One can also keep just the neighbour sums and use both X at once.
All neighbours of any fixed i are mutually orthogonal, so

    ∑_{z in A∪B, k_z>0} |Q_z|²/k_z ≤ rΔ.

These inequalities retain information about the individual
neighbourhoods of the undisplayed rows through the counts k_z.

## 3. Checking V

First join d,e to **all** A-events that see neither member of the
respective pair. These additions preserve triangle freedom and
the displayed B-contacts. In each of A,B group events z by their
contacts in the displayed rows, the count k=k_z, and the following
extra information.

* In A use also the contacts in U. No triangle is allowed, and
  the contacts with d,e are fixed by the preceding additions.
* In B keep each named column separately with its prescribed
  contacts and k=0. Other B-events cannot meet d or e.

Each event sees at least one and at most eight rows, with at
most nine contacts in total by [Theorem 3.93m](34-strict-total.md).
Count ten events on each side, one per named column, and require
at least one A-contact at every displayed event.

In each class retain the count and the sum H of the real Gram
matrices obtained by projecting these vectors by L_z:

    ψ, (f_i,Π_A f_i,Π_B f_i) for rows i in I, f_j for columns j in U.

The state projects to f_z. On a row the projection of f_i equals
that of Π_X f_i and vanishes on a non-contact. The projection of
Π_Y f_i, for Y the other of A,B, vanishes on a contact by triangle
freedom. For a column vector use zero in A on a non-contact,
and in B use f_z only at the column itself and zero otherwise.

Sum H over the classes of X. The corresponding restriction of
G minus this sum is positive semidefinite by orthogonal projection.
Whenever Π_X applied to an anchor is a label in G, entries of
the sum against that anchor equal the G entries against the
projected label. At each named column z in B the state row of H
equals the f_z row of G on these anchors.

Use 3/44≤t_z≤1 with the [caps](40-low-mass.md) 9/25 and 14/15
for C-degrees one and two. Bessel and t_i≤1 give
∑_{i in C}|L_z f_i|²≤1. For k>0 require

    k(1−∑_{i in I}|L_z f_i|²) ≥ |L_z F|²

by Cauchy. For k=0 keep the upper bound and L_z F=0.
Sum these tests within each class. The same matrices evaluate
the variance inequalities in §2 since

    Q_z=(r−3k)f_z + (k−r)∑_{i in I} L_z f_i
                      + 2k∑_{i in I} L_z Π_Y f_i.

For k=0,r set all inner products of Q_z with projected anchors
to zero.

The [data](../search/degree30/path_exception.json.gz) give integer
multipliers for equations and nonnegative forms and integer Gram
factors for the positive semidefinite blocks. The combined form is
nonnegative, but its constant plus ten times the sum of absolute
nonconstant coefficients is strictly negative. Every variable has
absolute value at most ten, by the count limit and Cauchy for sums
of projections of anchors of squared norm at most nine. These
contradictions complete the proof. ∎

    python -S search/degree30/verify_path_exception.py
