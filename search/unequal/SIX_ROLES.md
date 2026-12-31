# Partitioning the ten opposite a six into the eleven

[Generator and checker](six_roles.py) · [Integer certificates](six_roles.json.gz) · [Earlier list restrictions](SIX_INTO_ELEVEN.md)

Assume a positive $(10,10,11)$ realization over either field in any
dimension and a maximal triangle-free extension with all directed
degrees at least three. In one ten $A$, let $x$ see six members $W$
of the eleven $B$. Write $U=B\setminus W$ and $Y=N_T(x)$ for the
neighbors in the other ten. Then $k=|Y|$ is three or four. Each
$y_i\in Y$ sees three or four positions of $U$. Encode its omissions
$M_i=U\setminus N_B(y_i)$ by bits $1,2,4,8,16$.

**Result. Every event seeing six in the eleven sees exactly three in the other ten.**
Of those three neighbors, at most two can see four positions of $U$.
If two do, the third must omit two positions different from both
singleton omissions. If two of the three lists are comparable,
the three omissions must be $(1,3,12)$ up to relabeling.

**A six from one ten into the eleven cannot be adjacent to a six
from the opposite ten into the first.** Equivalently, every member
of $Y$ sees at most five events of $A$.

Together with the [six into a ten](SIX_ACROSS.md), this forces the
directed degrees at **every** event attaining six to be $(6,3)$
in some order. This does not exclude such events, or apply to
completions with a degree one or two.

## Distributing the nine other events of A

For $a\in A$ write $P(a)=N_B(a)\cap U$. Its neighbors in $Y$
are determined by
$$
 S(a)=\{i:P(a)\subseteq M_i\}.
$$
Indeed, contact with $y_i$ forbids intersection with $U\setminus M_i$
by triangle freedom. A missing pair must have such an intersection
by maximality. In particular $S(a)$ is full exactly when $P(a)$ is
empty, since the lists at $Y$ cover $U$.

Partition the ten by $S(a)$, separating $x$ as a singleton. Generate
the possible classes from the subsets of the five positions. Distribute
nine events among these classes by nonnegative counts, reducing by
the permutations of $U$ that preserve the collection of omissions.
This step uses no choices of contacts in $W$ or $T\setminus Y$.

For the resulting lists $L_i=N_A(y_i)$ use the following tests.

1. Their sizes lie between three and six by the minimum degree and
   the [degree-seven exclusion](SEVEN_SHADOW.md), and at most
   [one can be six](SIX_INTO_TENS.md).
2. $M_i\supseteq M_j$ holds exactly when $L_i\supseteq L_j$ by
   [reverse inclusion](CHAIN.md). For three rows, if every pair has
   one private position on each side for each endpoint, both sets of
   lists must be [additions to a common core](ONE_STEP.md#incomparable-lists-differing-by-one-exchange).
   Thus the intersection of those three $L$ lists has size $|L_i|-1$
   and the union of their three omissions has size $|M_i|+1$.
3. Three $L$ lists have at most three common positions and four
   lists have at most two by the
   [three-by-four exclusion](THREE_BY_FOUR.md). For $k=3$ with
   three common positions, one of these positions is $x$, which
   has no private neighbor relative to the other two. Thus $Y$ must
   be the heavier side of this
   [three-by-three](THREE_BY_THREE.md). Each member must have a
   private neighbor in $A$, every $L$ list has size at least four
   and at least one has size at least five.

For each nonempty class keep the possible subsets $P$ producing that
class. The next two rules discard subsets. Repeat until unchanged.

* Each $b\in U$ needs three neighbors in $A$. Count every event in
  a class where some retained subset contains $b$. Fewer than three
  is impossible. At exactly three, all these events must see $b$.
* For every $b\in M_i$, the pair $b,y_i$ needs a common neighbor in
  $A$. Count the same events with $i\in S(a)$. Zero is impossible,
  and a unique possible witness must see $b$.

Stop a case if some occupied class has no subset left. If two
positions of $U$ have identical membership in every remaining
subset in every occupied class, they have identical $A$-lists.
Merging their weighted vectors would violate the
[exclusion at thirty](../audit30/README.md).

## Grouped projection test

Use $x$ and the remaining nonempty classes in $A$, the individual
$y_i$ and the rest of $T$, and the five individual positions of $U$
and the group $W$ in $B$. Specify the exact lists of $x$ and each
$y_i$. For a class in $A$, prescribe a contact to a position of $U$
only if all of its remaining subsets contain that position. Forbid
the contact if none contains it. Leave all other cross contacts open.

Use the [grouped projection conditions](SEVEN_SHADOW.md#verification)
with the integer residual bound ten. Average only over permutations
of $U$ preserving both the omissions and the occupied class sizes
under the induced permutation of $Y$. Where the group is trivial
keep a principal submatrix of the full Gram after deleting dependent
columns. The test only depends on the specified group relations.
Every actual example would give one of the tested systems.

| $k$ | Omission masks up to relabeling | Class distributions | Strict contradictions |
| ---: | --- | ---: | ---: |
| 3 | $(1,2,4)$ | 1 | 1 |
| 3 | $(1,2,5)$ | 5 | 5 |
| 3 | $(1,3,6)$ | 15 | 15 |
| 3 | $(1,3,12)$ with a six into $A$ | 3 | 3 |
| 3 | $(3,5,24)$ with a six into $A$ | 2 | 2 |
| 4 | $(1,2,12,20)$ | 14 | 14 |
| 4 | $(1,6,10,18)$ | 7 | 7 |
| 4 | $(1,6,10,20)$ | 32 | 32 |
| 4 | $(3,5,6,24)$ | 41 | 41 |
| 4 | $(3,5,9,18)$ | 42 | 42 |
| 4 | $(3,5,10,20)$ | 86 | 86 |

This exhausts the [six four-row families](SIX_INTO_ELEVEN.md#four-lists-on-five-positions).
The final family has four omitted pairs along the path $8,2,1,4,16$,
naming each position by its bit. The only other three-row family
with at least two singleton omissions is $(1,2,12)$, giving the
stated disjointness. A comparable pair requires a singleton
contained in a double omission. Among the ten three-row types only
$(1,2,5),(1,3,6),(1,3,12)$ have such a pair.

To check the last two three-row entries of the table, count the
neighbors of each $y_i$ by summing the sizes of all classes with
$i\in S$. Among all 179 distributions only five give a six.
For $(1,3,12)$ their nonzero sizes in mask order $7,4,3,2,0$
are $(2,1,k,4-k,3)$ for $k=1,2,3$. For $(3,5,24)$ they have
sizes $(s,6-s,1,1,2)$ in mask order $7,4,2,1,0$, with $s=2,3$.
Here the bits of a class encode membership in $Y$ in the displayed
order, starting at bit 1. This covers every possible contact
between the two kinds of six. It leaves nonadjacent pairs open.

To keep the numerical proposals within memory, some tests used a
principal submatrix of the largest Gram block. Insert zero rows
and columns in the triangular factor at every omitted index.
This leaves the integer contraction unchanged. The checker always
works on the full blocks. No condition on the numerical solve or
its choice of principal submatrix is needed for verification.

Run `python3 -B -S six_roles.py`. All 248 upper bounds are strictly
negative. The largest is $-117994730855495594$. Regeneration is
optional with `python3 -B six_roles.py --generate`. A surviving family
need not be realizable.

## Coverage check

Use `python3 -B -S audit_six_roles.py` for the
[independent reconstruction](audit_six_roles.py). It first builds
the initial families from column masks. For each class $S$ it
computes its largest possible contact set
$$
 H_S=U\setminus\bigcup_{i\in S}N_B(y_i).
$$
A subset of $H_S$ works for this class exactly when it hits
every $N_B(y_i)$ for $i\notin S$. Thus whenever the class
exists, $H_S$ itself works. For the degree and witness lower bounds
alone all other events may take these largest sets. This permits a
one-step check of the forced positions independent of the propagation
loop.

Across all ten initial three-row types the checker finds 282
labelled distributions, or 179 after relabeling. Across all six
initial four-row types the counts are 426 and 222. It compares all
401 representatives, including the forced contacts, remaining subset
choices and permutations. Only the families in the table above are
claimed excluded here. For those it also reconstructs the grouped
conditions and compares two integer expansions of each certificate.
This replay checked 4,258,115 ordered pairs of columns.
