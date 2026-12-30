# Hitting five bases through dimension ten

**Theorem (computer-assisted).** Given four disjoint orthonormal bases in
complex dimension $d\le10$, **any five** further bases from their union can
be hit simultaneously by a pairwise nonorthogonal transversal. In a KS
example the blocker rows must therefore add at least **six independent
constraints** to the rows already hit by every transversal. In particular
the ray projectors span a real space of dimension at most **$4d-9$**.

The [quantitative extension](fivegap.md) bounds the dimension even
when each row has unused dimensions.

Take five bases. If some ray lies in at least three, use [the two-basis
theorem](hidden.md) at that ray. Otherwise some ray belongs to exactly
two, by counting $5d$ memberships on $4d$ rays. The rest of the proof
works at any such ray. It uses only one more integer certificate.

## Unused vertices are mutually orthogonal

This part holds in all dimensions and at arbitrary rank. Suppose all
vertices carry rank-$r$ projections in dimension $dr$. The four covers
and the five further rows each resolve the identity. Assume no vertex
belongs to more than two of the five rows. Use $D$ for the doubly used
vertices, $O$ for those omitted by all five, and put
$$
 M=\sum_{v\in D}P_v,\qquad Q=\sum_{v\in O}P_v .
$$
Subtracting the sum over the four covers from the sum over the five rows
gives $M=I+Q$. Among any three members of $D$, two share a row, since
six distinct labels would be needed otherwise. Thus every term with
three distinct indices in $\operatorname{tr}M^3$ vanishes. The terms
with exactly two distinct indices total
$3(\operatorname{tr}M^2-\operatorname{tr}M)$. Hence
$$
 0=\operatorname{tr}(M^3-3M^2+2M)=\operatorname{tr}(Q^3-Q).
$$
But $Q$ is positive with trace $r|O|$ and rank at most $r|O|$.
By strict convexity of $t^3$ on $[0,\infty)$, the nonzero eigenvalues
are all one. For example, pad the eigenvalue list to $r|O|$ with zeros
and use Jensen's inequality when $O$ is nonempty. This proves that $Q$
is a projection. Expanding $\operatorname{tr}(Q^2-Q)=0$ now gives
pairwise orthogonality in $O$.

## Through a doubly used vertex

Fix $x\in D$ and write $W=P_x$. Say two vertices see each other
when the product of their projections is nonzero. Retain the vertices
in the other covers seeing $x$. In each of the three covers group
these by membership count $0,1,2$ and denote their sum projections
by $O_i,L_i,D_i$, respectively.

The $D_i$ are pairwise orthogonal. Every retained doubly used vertex
takes two of the three labels missing $x$, so any two have a common
label. The $O_i$ are pairwise orthogonal by the trace identity. With
$A=\sum_i D_i$ and $B=\sum_i O_i$, both projections, we obtain
$$
 (O_i+L_i+D_i)W=W,\qquad (A-B)W=0 .
$$
Indeed $MW=W+AW$ and $QW=BW$.

Assume no transversal through $x$ hits all five rows. A transversal
cannot contain two omitted vertices, and it meets any row at most
once. Thus its three remaining counts can only be $0,1,1$ in some
order. This has two consequences.

* Any triple of groups from distinct remaining covers with a different
  count pattern has zero product trace. Expand over vertices as in
  [the grouped projection argument](README.md).
* No member of a $D_i$ extends with $x$ to any transversal. The overlap
  bound in that argument gives $\operatorname{tr}(D_i)\ge9\operatorname{tr}(WD_i)$.

Use the same trace matrices and integer check, with $\tau=\operatorname{tr}/r$.
Test **five108** uses group codes $0,1,7$ for $O_i,L_i,D_i$. The three
cover sums are the rows, and $A,B,I-A,I-B$ are additional projections.
The second identity above is multiplied by two further letters and
traced. Average over permutations of the three covers. The test
rules out $\tau(I)\le54/5$, with 11 used to control rounding.
Consequently in dimension $dr$ with $d\le10$ the required transversal
through $x$ exists. This also applies if only prescribed orthogonalities
must be avoided, since every nonzero product avoids such a prescription.

The [triply used case](hidden.md) also works at arbitrary rank. Finally select a basis
of the quotient of incidence rows as in Corollary 5.29. If five or
fewer suffice, repeat rows to apply the theorem, or just choose a
transversal if none are needed. Any transversal hitting the generators
hits all bases. Thus the quotient has dimension at least six for a KS
union. The four cover rows contribute another four and all basis rows
map to $I$ under the projector sum. This gives at least nine linear
dependencies and hence the bound $4d-9$, giving 27 and 31 in dimensions nine and ten.

## Dimension eleven with multiplicity at most two

In dimension eleven the same argument works through every doubly used
ray if no ray belongs to three of the five rows. Use the same model
as in **five108**, fixing the first other cover under the averaging,
and add the positive operator $3I-2B-\sum_i L_i$. Indeed the sum of
all single projectors is $5I-2M=3I-2Q$, so removing the unretained
parts preserves the positive inequality. The traces $n-u$ and $o$ in
the checker count respectively all retained omissions and those in
the first other cover.

The tests **five11low** and **five11high** exclude at most three and at
least five retained omissions respectively. Thus there are four, since
the normalized trace is an integer at equal rank. But after fixing this total, **five11cap**
excludes two or more retained omissions in any one other cover. The
three other covers then have room for only three in total.
