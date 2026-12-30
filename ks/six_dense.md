# A support restriction for both routes

**Claim.** In any four-basis KS union every ray has at least three nonorthogonal neighbours in each other covering basis. Thus an internal basis meeting more than one covering basis has at most $d-3$ rays in any one of them. In particular the $4+1+1$ case of the dimension-six search in §5.3 can be dropped.

**Proof.** By [§5.1](../RESULTS.md) the four bases are disjoint, so support size one is excluded. Suppose $w$ in the first basis has support exactly $b_1,b_2$ in the second. Write $q_i=P_{b_i}w$, so $w=q_1+q_2$. Let $C,D$ be the positive supports of $w$ in the last two bases. Write $x(S)=\sum_{r\in S}P_r w$ for subsets of $C\cup D$.

Let $\mathcal G$ consist of all orthogonal subsets of $C\cup D$ with $x(G)=w$, including $C,D$. Let $\mathcal F_i$ consist of all orthogonal subsets with $x(F)=q_i$ and every member orthogonal to $b_{3-i}$. Every member of such an $F$ is adjacent to $b_i$, since it has nonzero overlap with $w$.

An internal basis missing $w$, restricted to rays nonorthogonal to $w$, either contains both $b$'s, is in $\mathcal G$, or consists of $b_{3-i}$ and a member of $\mathcal F_i$. This follows by expanding $w$ in that basis. To colour with $w,b_i$, it therefore suffices to find nonorthogonal $c\in C,d\in D$, both adjacent to $b_i$, hitting all members of $\mathcal G$ and $\mathcal F_i$. Pairwise nonorthogonality ensures that every hit is unique.

We use the two-context coupling of §5.1. For a state supported on $C$ and $D$, the two Born distributions admit a joint distribution on nonorthogonal pairs. Every orthogonal subset of $C\cup D$ of total Born weight 1 is hit almost surely, by taking the expected number of hits. The families are finite.

**Case 1.** Some $\mathcal F_i$ has two distinct members $U\cup V$ and $U'\cup V'$ split across $C,D$. Then
$$
x(U\setminus U')-x(V'\setminus V)=x(U'\setminus U)-x(V\setminus V').
$$
The two sides are orthogonal by orthogonality within the bases and within each member. Hence they vanish. Interchanging the members if necessary gives $h=x(U\setminus U')=x(V'\setminus V)\ne0$. All its supported rays in both bases are adjacent to $b_i$. Also $\langle h,w\rangle=\langle h,q_i\rangle=\|h\|^2$. For any $S$ in $\mathcal G$ or $\mathcal F_i$, $\langle h,x(S)\rangle=\sum_{r\in S}\|P_rh\|^2$ because $P_r h$ equals either $P_r w$ or zero on both bases. Thus the normalized state $h$ gives every such set weight 1. The coupling supplies the desired pair.

**Case 2.** Some $\mathcal F_i$ has a unique member $U\cup V$. Assume $U\subset C$ is nonempty, exchanging the bases if needed. Label each $c\in C$ by $L(c)=\{G\in\mathcal G:c\in G\}$ and each $d\in D$ by $L(d)=\{G\in\mathcal G:d\notin G\}$. Every nonorthogonal pair has $L(c)\subseteq L(d)$, with equality precisely when the pair hits every $G$.

For each label $L$, its two classes $C_L,D_L$ have equal Born mass in state $w$, since the coupling hits all $G$. In fact $x(C_L)=x(D_L)$. Induct in increasing label size. The projection of $w$ on the span of $D_L$ sees only $C$-classes with label contained in $L$. By induction, all smaller such class sums equal their $D$-class sums and project to zero. Thus $x(C_L)$ projects to $x(D_L)$ and equality of norms proves the assertion.

Choose an inclusion-minimal label $L$ among members of $U$. Then
$$
\langle x(D_L),x(U)\rangle=\|x(C_L\cap U)\|^2>0.
$$
Some $d\in D_L$ has nonzero overlap with $x(U)$. It cannot belong to $V$, so its overlap with $q_i=x(U)+x(V)$ is nonzero. Some $c\in U$ is adjacent to $d$, and its label must equal $L$ by minimality. This pair hits the unique member as well as all $G$.

**Case 3.** Both $\mathcal F_i$ are empty. Some $c\in C$ must be adjacent to both $b$'s. Otherwise $C$ partitions into classes $C_i$ adjacent only to $b_i$. In that case $x(C_i)=P_{C_i}q_i$, where $P_{C_i}$ projects onto the class span, and $\|P_{C_i}q_i\|^2=\langle q_i,w\rangle=\|q_i\|^2$. Hence $C_i\in\mathcal F_i$, a contradiction. Choose a $d$ paired to this $c$ in a coupling for $w$. It is adjacent to at least one $b_i$, completing the colouring.

In all cases the proposed KS union admits a colouring. Finally, a ray outside any one piece of a mixed internal basis is orthogonal to that entire piece, so it needs at least three other coordinates in the piece's covering basis. This proves the size restriction.

## Dimension six with at least four neighbours in each other basis

**Computer-assisted proposition.** If a four-cover KS set exists in dimension
six, some transition row has support of size exactly three.

By the preceding argument it is enough to rule out supports of size at least
four everywhere. Work with the actual nonzero overlaps. The four covers
are disjoint. Every ray belongs to a nonorthogonal transversal by §5.2 of
[RESULTS](../RESULTS.md), since a triangle-free neighbourhood on at most
18 rays cannot give the required three-context paradox.

Every such transversal must miss a basis, called a blocker. A blocker meets
at least three covers by Lemma 5.5. Each piece has size at most two, since
a vertex of a different piece has at least four nonzero coordinates in
that cover. If some blocker has shape $2+2+2$, fix one and a transversal it
misses. Otherwise fix a $2+2+1+1$ blocker and a transversal it misses. The
second case still permits $2+2+2$ bases meeting every transversal.

### Reduction to SAT

The generator [six_dense.py](six_dense.py) uses a variable for orthogonality
on each cross pair. The fixed blocker occupies the first positions of
the corresponding bases, the fixed transversal the last. The remaining
constraints are necessary for any realization.

* No row of a cross block has three orthogonalities. For each pair of
  exterior rays, expansion through a cover or the fixed blocker has at
  least one nonzero term if the pair is nonorthogonal, and never exactly
  one if the pair is orthogonal.
* Each ray lies on a transversal. Every transversal requires at least one
  disjoint blocker among the eligible six-subsets. The Boolean variables for
  these events are conjunctions of pair conditions.
* A ray outside a basis has at least two nonzero coordinates in it, since
  all 24 rays are distinct. Thus two different bases cannot share five
  rays. These tests are used both as filters with forced pairs and as
  conditional clauses for the candidate bases. The other filters simply
  reject forced conflicts with the row bound or the transversal.
* Permutations within the fixed blocker pieces, within the unused positions
  of each part, and of parts of equal fixed size preserve the problem.
  Choose a lexicographically least labelling of the orthogonality bits.
  Its comparison with each generator holds simultaneously. The auxiliary
  prefix bits can be taken to indicate actual equality so far.

Both cases are UNSAT. The independent proof checker verified each generated
CNF and binary proof. This check covers the SAT inference. The reduction
above explains the mathematical assumptions and the symmetry choices.

| Fixed blocker | Variables | Clauses | Candidate blockers | Core lemmas |
|---|---:|---:|---:|---:|
| $2+2+2$ | 10,224 | 336,347 | 5,275 | 487,129 |
| $2+2+1+1$ | 9,316 | 298,928 | 4,381 | 505,392 |

### Reproduction

The runs used Python 3.12, python-sat 1.9.dev20, CaDiCaL 1.9.5 and
[drat-trim](https://github.com/marijnheule/drat-trim/tree/cf8a676ffcc7ef5a47124bbafc9b680a2df333e0).
With `drat-trim` on the path, run from the repository root in an environment
with python-sat installed. Allow about 1 GiB for the two regenerated proofs
and DIMACS files. They are omitted from the repository.

```sh
proofs=$(mktemp -d)
for shape in 222 2211
do
    python ks/six_dense.py "$shape" --proof-dir "$proofs" &&
    drat-trim "$proofs/$shape.cnf" "$proofs/$shape.drat" -i
done
```

The expected verdict in both cases is `s VERIFIED`.

## The combined dimension bound

**Theorem.** A four-cover KS set requires $d\ge 7$. In dimensions seven and
eight all support sizes must be at least four.

The first proof in this note gives minimum support three. The
[short-chain argument and integer certificates](support3/README.md)
then exclude a row of size three through dimension eight. This leaves
minimum support four. For $d\le5$ there is no possible mixed basis,
because each of its four pieces has size at most $d-4$ and
$4(d-4)<d$. A nonorthogonal transversal exists by choosing
successive rays and avoiding at most one forbidden ray per previous
choice when $4\le d\le5$. Smaller dimensions cannot have support four.
This gives a second proof through dimension five, independent of the
earlier SAT search. For $d=6$ the two dense cases above finish the proof.

## A complementary bound when all supports are large

The [two-thirds theorem](two_thirds.md) now gives the conclusion for all
$d\ge3s$, including $d=6$, $s=2$. The earlier argument below is shorter
in its narrower range.

**Proposition.** Put $s\ge2$ and let $d=4s-1$ or $4s$. If every ray has
at most $s$ zero coordinates in each other cover then the union is
colourable. Thus a four-cover KS set in dimension seven must have a
transition row of size **exactly four**. In dimension eight the minimum
support is four or five.

By §5.1 it suffices to treat disjoint covers. Every mixed basis has at
most $s$ rays in each cover. It therefore has three pieces of size $s$
and one of size $s-1$, or four of size $s$.

Two distinct mixed bases must be disjoint. Indeed, suppose they share
a ray in part $i$. There is another part $j$ in which both pieces are
full (size $s$), since at most two parts are short in either basis
combined. The two pieces in $j$ are identical, since both exhaust the
zeros of the common ray in $j$. A ray of this common piece has at most
$s$ zeros in each other part. Thus the union of the two bases has at
most $4s\le d+1$ rays. Distinct orthonormal bases cannot share $d-1$
rays since the last ray is uniquely determined.

There are now at most four mixed bases. Assign them distinct parts
where they have a full piece. Hall's condition holds for any subfamily
of at most three because each basis has at least three full pieces.
Four bases cannot all be short in the same part since their full pieces
would require $4s$ places in another part of size $4s-1$.

Select a ray from each assigned piece, successively, maintaining pairwise
nonorthogonality. A previous selection in a full part of the current
basis cannot conflict. All zeros there are already used by the current
basis, which is disjoint from the previous one. There is at most one
previous selection in the short part. It can forbid at most one ray of
the assigned piece, since the earlier basis uses at least $s-1$ of its
zeros in the assigned part. This leaves a choice because $s\ge2$.
Finally fill any unchosen parts in order. At most $3s<d$ rays are
forbidden at each step. The transversal meets every mixed basis, proving
the proposition.
