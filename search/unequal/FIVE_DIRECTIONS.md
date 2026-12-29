# A ten has at most five low directions at 31 events

**Theorem.** In any **maximal** triangle-free extension of a positive
$(10,10,11)$ realization, at most **five of the twenty directed
degrees** starting in one ten are at most two. This counts both
directions of an event low toward both other contexts. There are at
most two such events in one ten. There are none if the ten has five
distinct low events.

This sharpens [the bound on distinct events](FIVE_COMBINED.md)
for this size and maximality assumption. It holds in every dimension
over either field. The key is averaging a fourth marked event over
the nine other rows of the ten.

Write $C$ for the ten of interest, $A,B$ for the other contexts,
$t_i=9p_i$ and $\delta_i=1-t_i$. We prove two estimates.

## 1. An event with both degrees two

If $x\in C$ sees two events in each of $A,B$, then
$$
t_x<16/25. \tag{1}
$$
Call the four neighbors $a_1,a_2$ and $b_1,b_2$. No $a_i$ sees a
$b_j$. Every other member of $A$ sees at least one of $b_1,b_2$
by maximality at $x$. Group those members by their nonempty masks
$1,2,3$ on the two $b$'s. Do likewise in $B$.

Every $y\in C-\{x\}$ sees at most one $a$ and at most one $b$.
Indeed a row seeing both $a$'s can only see $b_1,b_2$ in $B$.
It cannot see just one by [the singleton
theorem](../../exclusions/45-leaf-edge.md) since $x$ has degree two
there. Seeing both would give the same $B$ list as $x$, permitting
merger to nine facing a ten. This is impossible by
[the nine-ten bound](../../exclusions/01-basic-bounds.md).
The other side is identical.

### Averaging the marked row

Use the [grouped projection model](SEVEN_SHADOW.md#verification)
with the following thirteen groups.

* In $C$ use $x,y,R=C-\{x,y\}$ of sizes $1,1,8$.
* On either opposite side use the two named events and the three
  mask groups. Give the latter size upper bounds nine, allowing
  empty groups. This upper bound works after interchanging $A,B$.
  Enlarging a size only loosens the mass and union inequalities
  and adds a nonnegative diagonal entry to the trace constraint.

Use the stated contacts and noncontacts at $x$ and at the four
named neighbors. Include $y$'s exact contacts on the four neighbors
and forbid contacts of $y$ into any mask group sharing such a
neighbor. Leave all else unspecified. Up to exchanging the two
neighbors on either side and exchanging the sides, the masks
of $y$ are $(0,0),(1,0),(1,1)$, where 1 means seeing the first
named event. Use the symmetry reduction only under the subgroup
preserving this displayed pattern.

For each pattern sum the Gram matrices over all rows $y$ giving
that pattern, dividing by nine. Thus the usual constant one in
the model becomes the fraction of these rows among the nine. These
three nonnegative constants sum to one. Within a pattern, average
over all relabelings bringing the row to that pattern. Consequently
no symmetry of the original realization is needed.

### Equations shared by the three patterns

Write $F_i$ for the sum of weighted event vectors in group $i$ and
$P_i$ for the projection on the span of that group. Write
$D=C-\{x\}$. The vectors $F_D=F_y+F_R$ and
$P_D F_i=P_yF_i+P_RF_i$ are independent of the choice of $y$
for fixed $i$. Use as fixed groups $x$ and the ten groups outside
$C$. Let $G$ run over their vectors, projections of these vectors
on fixed groups, and projections of the outside vectors on $D$.

Pair the following three vectors against $G$, with $i$ any outside
group in the last two lines:
$$
9F_y-F_D,\qquad
9P_i F_y-P_i F_D,\qquad
9P_y F_i-P_D F_i.
$$
Each vector sums to zero over the nine choices of $y$, since
$\sum_y F_y=F_D$ and $\sum_y P_y=P_D$. In the reduced coordinates
sum each **product** over the full group of eight relabelings of the
fixed groups before summing across patterns. This symmetrization
removes dependence on how each $y$ was sent to its canonical mask.
Indeed it pairs $9F_y-F_D$, or its projected counterpart, against
the same list of relabeled fixed data for every $y$.

The first integer test contradicts $225p_x\ge16$, proving (1).
The variable $p_x$ used here is the sum of the three scaled group
masses at $x$.

## 2. Two other rows low in different directions

Suppose now that $x$ as above exists and there are four further low
events of $C$. All four are single-direction low by the deficit
calculation below. Let $y,z$ be any two assigned to opposite
directions, $y$ seeing precisely $a_1,a_2$ in $A$ and $z$ precisely
$b_1,b_2$ in $B$. These are **new** marks for this second test. Then
$$
3t_y+t_z<84/25. \tag{2}
$$

The [simplex inequality](SIMPLEX.md) gives $t_i<45/53$ on low rows.
No singleton exists since a deficit $16/25$ and four more deficits
above $8/53$ would exceed one. For any row $u\ne y,x$, the deficits
outside $u,y$ include $\delta_x>9/25$ and at least two other low
deficits. Hence $\delta_u+\delta_y<2/5$. The
[chain bound](CHAIN.md) prevents $u$ from seeing both $a$'s.
For $u=x$ this would give equal lists and a merger as above.
The same reasoning applies to $z$ and the $b$'s.

Record the four possible edges $a_i b_j$ in a binary matrix.
If it is empty, the projections $P_A f_y$ and $P_B f_z$ are
orthogonal. This single zero suffices for the length-two
[chain test](CHAIN.md), giving $t_y+t_z<8/5$. Thus (2) holds
since $8/5+2(45/53)<84/25$.

Otherwise the matrix, read in row order from the low bit, has six
possibilities $1,3,5,7,9,15$ up to row and column permutations.
Do not identify a matrix with its transpose. Use the
[three-projection Gram test](MIXED_LOW.md#projection-test-and-verification)
as follows.

* In $C$ keep $y,z$ and group the rest by the two masks on the
  $a$'s and $b$'s, each mask $0,1,2$. Omit a mask pair containing
  a cross edge.
* In $A$ keep the two $a$'s and group the rest by all four masks
  on the $b$'s. Do likewise in $B$. Require the displayed contacts
  and noncontacts. A shared marked neighbor forbids a contact.
* By maximality $y$ sees precisely the members of $B$ missing
  both $a$'s. Likewise $z$ sees precisely the members of $A$
  missing both $b$'s. Leave all else unspecified.
* Only the six named events have count one. For any union whose
  complement consists entirely of named events, use as upper count
  the context size bound minus the number in the complement.
  The bounds are ten in $C$, eleven in both opposite contexts.
  Impose $23425p_i\le2209$ at $y,z$.

The six further integer tests contradict $75(3p_y+p_z)\ge28$.
This proves (2) in either ordering.

## Counting directions

The sum of deficits in $C$ is one. Every low event costs more than
$8/53$. Every event low on both sides costs more than $9/25$ by
(1) or by the singleton bound. Thus three events low on both
sides are impossible. Two such events allow at most one other low
event, since $2(9/25)+2(8/53)>1$.

By [the combined bound](FIVE_COMBINED.md), six low directions would
therefore require exactly five low events, one low on both sides.
None is a singleton, so call that event $x$ as in (1). The four
others cannot all point the same way, since this would give five
low events toward one context, contrary to [the individual
bound](FIVEANY.md).

* For a three-one split, apply (2) to each of the three against
  the one. The mean left side is the sum of the four scaled masses.
* For a two-two split pair the two sides by a matching. Average
  (2) over both matched pairs and both orderings. Again the mean
  is the sum of the four scaled masses.

Adding (1) gives a sum below $(84+16)/25=4$ on the five low events.
The other five contribute at most five. This contradicts the total
nine.

## Verification

Run **python3 -B -S five_directions.py** for the [integer
check](five_directions.py) of the [eight certificates](five_directions.json.gz).
Each integer combination of equalities, nonnegative rows and factored
PSD weights has constant plus ten times its absolute nonconstant
coefficient sum strictly negative. This is impossible since the
variables are Gram entries of modulus at most one, scaled pattern
fractions, or trace terms summing at most nine contributions of
modulus at most one. Optional regeneration uses
**python3 -B five_directions.py --generate**.

The additional certificate labeled `eleven` is used in the
[eleven-direction bound](ELEVEN_DIRECTIONS.md).
Run **python3 -B -S control_directions.py** for an
[exact check](control_directions.py) of the averaged equations on
a formal signed support. This tests the identities, with no PSD or
realizability claim.
