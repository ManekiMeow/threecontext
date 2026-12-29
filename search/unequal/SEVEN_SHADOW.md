# No degree seven when all directed degrees are at least three

**Result.** In any maximal triangle-free extension of a positive
$(10,10,11)$ three-context GHZ realization with all directed degrees at
least three, every directed degree is at most six. There is no restriction
on dimension or on the field (real or complex).

Suppose an event $x$ of a context $A$ misses at most three members of a
context $B$. Each of its at least three neighbors in the remaining
context $T$ must see exactly those three members. Merge three such
neighbors by adding their state-weighted vectors. This preserves triangle
freedom because their common $B$-list has no contacts with any of their
$A$-neighbors. It leaves at most nine in $T$, impossible opposite a ten
by [the nine-event argument](../audit30/input/inputs.md).
Thus each event misses at least four.

Only degree seven towards the eleven is left to consider. Write
$|A|=|T|=10$, $|B|=11$, $Y=N_T(x)$ and $U=B\setminus N_B(x)$ of
size four. By triangle freedom $N_B(Y)\subseteq U$. Four members of
$T$ must see at least five members of $B$ by
[strict expansion](SHIFTED_HALL.md). Hence $Y$ has exactly three members.
Their $B$-lists are distinct by the same merging argument, now merging
two in a ten. Each has size at least three. A full list $U$ would have
two inclusions differing by one, forbidden by [the one-step
bound](ONE_STEP.md). Label the lists
$$
U=\{b_1,b_2,b_3,b_*\},\qquad N_B(y_i)=U\setminus\{b_i\}.
$$

## Partition of A

Any row seeing two of the $y_i$ misses $U$ and therefore sees all three
by maximality. Let $S$ be the set seeing all three, $D_i$ those seeing
only $y_i$ among them and $E$ the remainder. The following facts
determine the contacts used by the checker.

* $x\in S$. Each member of $S$ misses all of $U$. Each member of $D_i$
  sees precisely $b_i$ in $U$. Indeed it must avoid the other three,
  and missing $b_i$ as well would force membership in $S$.
* Every $D_i$ is nonempty. The missing pair $y_i,b_i$ needs a common
  neighbor in $A$, which can only belong to $D_i$.
* Only members of $E$ can see $b_*$. In particular $|E|\ge3$, with
  all three contacts required when $|E|=3$.

Put $s=|S|$, $t_i=|D_i|$, ordered with $t_1\le t_2\le t_3$. Then
$t_i\ge\max(1,3-s)$ and $s+\sum t_i\le7$. For $s=2$ this gives
$111,112,113,122$, for $s=3$ it gives $111,112$, and for $s=4$ only
$111$. Seven integer certificates exclude these seven cases grouping
$T$ into the three $y_i$ and the remaining seven, $A$ into $x$,
$S\setminus\{x\}$, the $D_i$ and $E$, and $B$ into four singletons
in $U$ and the other seven. The larger $s$ cases are included directly
to avoid reliance on a prior three-by-three exclusion.

## The remaining profile

If $s=1$, all three $t_i=2$ and $|E|=3$. Each $b_i$ needs at least one
neighbor in $E$ since $D_i$ has only two members. For any
$z\in T\setminus Y$, its possible $A$-neighbors exclude $x$, exclude
$D_i$ if $z$ sees $b_i$, and exclude $E$ if $z$ sees $b_*$. Consequently
$z$ sees at most two members of $U$. Seeing $b_*$ and two others leaves
only a single $D_i$ available. Seeing $b_1,b_2,b_3$ leaves only $E$,
with at least one member forbidden because $b_1$ has a neighbor there.

Marking one such $z$, two more certificates exclude both double contacts
up to relabeling, $\{b_1,b_2\}$ and $\{b_1,b_*\}$. But every $b_i$ has
only two neighbors in $Y$ and therefore needs another $z_i\in T\setminus Y$.
These three witnesses must now be distinct, with
$N_B(z_i)\cap U=\{b_i\}$. The final certificate marks them simultaneously.
It leaves the other four members of $T$ unrestricted apart from missing
$x$. This exhausts the possibilities.

## Verification

Run `python3 -B -S seven_shadow.py` from this directory. The
[checker](seven_shadow.py) rebuilds the ten systems and verifies the
[separators](seven_shadow.json.gz) by integer arithmetic. Optional
regeneration uses `python3 -B seven_shadow.py --generate`.

In each system `relation` records forbidden, complete and undecided
pairs of groups. A complete pair means every member of one sees every
member of the other in the extension. It requires no nonzero overlap.
The masks for the marked $z$ use bits $1,2,4,8$ in the displayed order
of $U$. Use the [grouped projection inequalities](PAIR_FIVE.md).
For clarity the entire list is as follows.

* For group $i$ let $f_i$ be the sum of its state-weighted vectors,
  $R_i$ the orthogonal projection onto their span, $p_i=\|f_i\|^2$
  and $n_i$ its size. The $p_i$ in each context sum to one and
  $9p_i\le n_i$ by the individual cap.
* Take the real Gram matrix of $(i,h)=R_h f_i$ including $(i,i)=f_i$.
  Forbidden pairs of spans are orthogonal. Against a column in $h$,
  $f_i$ may be replaced by $R_h f_i$. For each opposite context
  $\sum_i R_h f_i=f_h$, used against every column.
* Two different projections of one singleton are orthogonal.
  For a complete pair $i,j$, $R_h f_i$ and $R_h f_j$ are orthogonal
  when $h$ is in the third context. More generally if $i,k$ are complete
  and $h$ is opposite $i$, then $R_h f_i$ is orthogonal to the span of
  $k$ when $h\ne k$. Indeed each event contributing to that projection
  sees a member of $i$, so cannot see any member of $k$ by triangle
  freedom, or is orthogonal by membership in the same context.
* For a nonsingleton $i$, consider the list $V(v)$ consisting of $v$
  and all allowed opposite $R_h v$. For normalized events $e$ in $i$,
  Cauchy gives
  $p_i\sum_e\operatorname{Gram}(V(e))-\operatorname{Gram}(V(f_i))\succeq0$.
  The first term has top entry $n_i p_i$, remaining diagonal and matching
  first-row entries $p_i\sum_e\|R_h e\|^2$, and zeros elsewhere.
* For a union of $n$ events within one context, sum vector $v$ and
  opposite projections $P,Q$, use
  $8\operatorname{Re}\langle Pv,Qv\rangle\le(n-1)\|v\|^2$.
  Indeed $(2P+2Q-I)$ preserves the norm of each event by triangle
  freedom, so the squared norm on $v$ is at most $n\|v\|^2$.

Average these linear conditions over simultaneous relabelings of the
indices preserving the displayed pattern. No symmetry of a realization is
assumed. The checker uses only two restrictions of the main Gram, to sums
over this group and to differences under one transposition. Removing
dependent rows for efficiency requires no claim of completeness. All
Gram entries have modulus at most one and the scaled traces at most
seven. Thus the [integer residual rule](MODEL.md) with coordinate bound
ten applies to every test.

## Independent checks and consequences

Run `python3 -B -S audit_seven.py` from this directory. The
[additional check](audit_seven.py) reconstructs the possible sizes,
rebuilds the forced and forbidden contacts by named cells, and checks
the identifications of all 98,842 ordered pairs of allowed columns
across the ten systems. It uses a second integer expansion to compare
every residual coefficient. The largest of the ten certified upper
bounds with coordinate bound ten is $-280441428805310933$. The two
arithmetic checks share the generator of the scalar conditions and
the choice of Gram restrictions. The two auxiliary checks
`python3 -B -S verify_shifted_hall.py` and `python3 -B -S one_step.py`
replay the expansion and inclusion certificates.

Consequently among the [eight count pairs](ROUND15.md#remaining-cases)
only $(1,0),(2,0),(3,0),(4,0)$ remain. The [four-unit bound](JOINT.md#four-units-above-five-when-all-degrees-are-at-least-three)
and [Theorem 1.19](JOINT_FIVE.md#exclusion-of-degrees-three-through-five)
show that **one to four events must reach six** if there is no degree
one or two. The argument here is independent of the large joint solve.
