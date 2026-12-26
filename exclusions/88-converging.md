# At most one singleton among all sixty side degrees

**Theorem 3.116ad (integer certificates).** In a (10,10,10)
realization, among all thirty events and both directions from each
event, **at most one side degree is one**. If it occurs its unique
neighbour sees two or three events back. The statements hold over
ℝ or ℂ in all dimensions, for actual supports and all triangle-free
extensions.

By [Theorem 3.116ac](87-double-singleton.md) and
[Theorem 3.116y](81-chain.md), two such directions must have a
common target context B. Assume x in C sees just b in B and y in A
sees just z in B. Work on the actual support. The reverse counts
are two or three by [Theorem 3.116ab](86-four-shape.md).

## 1. Completing two lists

In C join y to every event missing z. In A join x to every
event missing b. This is safe because the B-lists at x and y
are complete and remain unchanged. In particular x and y are
adjacent precisely when b and z are distinct.

If b=z, its A- and C-degrees are both three by
[Theorem 3.116p](67-no-eight.md) and Theorem 3.116ab.
Fix the seven labels x,b,y, then both other C-neighbours
of b and both other A-neighbours of b. All displayed edges
are those incident to b. The first test below excludes this case.

If b≠z, set

    S = N_C(b)∖{x},     T = N_A(z)∖{y}.

Fix x,b,z,y followed by S and T. Let n=|S|, m=|T|.
Every member of S sees exactly one of y,z and every member
of T sees exactly one of x,b. Write u for the number in S
seeing y and v for the number in T seeing x. Order these
events first in their respective groups. The known edges are

* xb, xy, yz and all b–S and z–T contacts,
* the indicated contacts with y or z on S and x or b on T.

Any additional displayed edge must go from one of the first u
rows of S to one of the first v rows of T. Indeed any other
S–T pair has a common B-neighbour. Retain the u by v binary
matrix of these contacts.

Exchange the sides to arrange (n,u)≤(m,v) lexicographically.
The possible pairs are 10,11,20,21,22. Take the least matrix
word under independent row and column permutations, reading
rows in order. This gives **28 tests before refinements**, with
no quotient by transposition in a tie. The code for a test is
n,u,m,v followed by its matrix word. In this calculation the
largest matrix to classify has size two by two.

## 2. Local tests and two exceptional patterns

Use the [local tests of Theorem 3.116ac](87-double-singleton.md),
retaining all named vertices separately. Use t≤9/25 at both x
and y. Their lists into B and the lists of b into C and z into
A are complete. For one extra event use all possible contacts
respecting those closed lists, triangle freedom and the two
completions in §1. In particular every additional A-event sees
exactly one of x,b, and every additional C-event sees exactly
one of y,z. Use no containment test here.

In addition to b=z this excludes 26 of the 28 patterns. In the
two remaining patterns **21211** and **22220110**, b sees three
C-events. Thus b sees between three and five A-events by
Theorem 3.116p and [Proposition 3.116c](36-leaf.md). Hence

    h = |N_A(x)| = 10−|N_A(b)| ∈ {5,6,7}.

Fix h by summing the fixed-label Gram entries over extra A-events
seeing x. This is h−1−v copies of the original Gram. For **21211**
all three tests contradict feasibility. For **22220110** we thus
exclude h=5,6. The latter pattern is unchanged by interchanging
the roles of x,y and b,z. Hence only h=|N_C(y)|=7 remains.

## 3. The last pattern

The labels are now x,b,z,y,4,5,6,7, with S={4,5}, T={6,7}.
The S–T edges are 4–7 and 5–6. Use the fixed count seven on
both sides. Each of (4,6) and (5,7) must have a common neighbour
in B outside b,z. Otherwise one could add that edge and obtain
the excluded three-entry pattern **22220111** up to relabelling.

For i in S or T let a be the count of extra neighbours in the
opposite context of the pair C,A, and d the count in B∖{b,z}.
The displayed contacts contribute two and one respectively.
Use

    d ≥ 2,     a+d ≤ 6,     a ≤ 4,     d ≤ 5.

The first follows from [Theorem 3.93w](45-leaf-edge.md) and
the second from the total bound nine. Either side degree seven
would imply (7,2) by the total bound and the two displayed
opposite contacts, contradicting
[Theorem 3.93ak](74-seven-singleton.md). Also each row of S
has a B-neighbour missed by its partner, since nonleaf rows in
a context with a singleton have incomparable neighbourhoods by
Proposition 3.92. Apply this to T as well.

Use also the following projected zeros, as in
[Proposition 3.116aa](85-leaf-shape.md). If the two target
contexts differ, a component projected onto a named event α is
orthogonal to any component of a second source j projected into
the third context relative to α and j, whenever α and j are
adjacent. Indeed every event there supporting a component of j
must miss α by triangle freedom. This applies to individual
components and to their sums, in either order.

Let ℓ be the number of additional A-events seeing both 4 and 5.
They miss b and therefore see x, so their contact set among
the displayed labels is exactly {0,4,5}. For ℓ=0,1 set the sum
of their fixed-label Gram matrices equal to ℓ times the original
Gram. Both cases give strict contradictions. By the same exchange
symmetry the pattern {3,6,7} in C must also occur at least twice.
Requiring these two lower bounds together gives the final strict
contradiction. This proves uniqueness on the actual support.
A singleton in an extension is already a singleton on that
support since all events have positive probability. ∎

**Corollary.** In the presence of a singleton, every other event
has both side degrees between two and six. Indeed seven would
force the other degree to be two by the bound nine, contradicting
Theorem 3.93ak. This holds in every extension retaining the
singleton.

## Verification

    python -S search/degree30/verify_converging.py
    python -S search/degree30/audit_converging.py

The [checker](../search/degree30/verify_converging.py) verifies
[35 integer certificates](../search/degree30/converging.json.gz),
one for b=z, 26 direct exclusions, three and two exclusions by h,
and the final three tests. It uses the residual bounds of
[Theorem 3.93ak](74-seven-singleton.md). The separate
[audit](../search/degree30/audit_converging.py) tests the final
linear identities on synthetic data. Only the integer replay is
needed for the sign of each bound.
