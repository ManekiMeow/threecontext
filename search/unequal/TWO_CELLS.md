# The two projections and four cells of a matched pair

The [degree-two injection](TRIPLES_TWO.md) also separates the
projection energy of the *pair sum* on each side. The two tests
use different groupings. This one retains the full union and
intersection data on both sides, dropping the individual degree
label of the first endpoint. Use any maximal triangle-free extension
with distinct $B$-lists in $A$. Positivity of the realization is
understood. No upper degree or dimension assumption enters.

Use physical order $(A,B,C)$ with sizes $(a,b,c)$. For an unordered
pair $y,z\in B$ write $U,I$ for its union and intersection in $A$,
and $D,W$ for its union and intersection in $C$. Require $I\ne\emptyset$
and fix $r=|D|$. Identify a set with the sum of its state-weighted vectors
when it appears in a Gram. Put $H=f_y+f_z$.

Take the eight columns
$$
\psi,H,P_AH,P_CH,U,I,D,W .
$$
The pair is matched if $N_B(x)=\{y,z\}$ for some $x\in A$.
There is at most one such $x$, and then
$D=C\setminus N_C(x)$ by maximality and triangle freedom. Thus the
matched pairs are in bijection with events $x\in A$ of ordered degree
$(2,c-r)$. For each matched pair append
$$
f_x, P_Bf_x, P_Cf_x .
$$
Both the sum of these eleven-column Grams on matches and the sum of
eight-column Grams on unmatched pairs are PSD.

## Computing the two sums

Work at Gram scale 100. To obtain the unmatched sum use all pairs minus
the first principal eight columns of the matched sum. For all pairs use
the same-context $(y,z)$ profiles in order $(B,A,C)$. Their cells give
each of the eight columns immediately. Use factor $5b(b-1)$ because
the pair Grams have scale ten and both orientations give the same entries.

For the matched sum take the following three inputs.

1. For a root $x$ of the indicated degree, $H=S_B(x)$ and
   $D=\psi-S_C(x)$. The [incidence matrices](JOINT_INCIDENCE.md#projected-incidence)
   give all products among $\psi,H,P_AH,P_CH,D,f_x,P_Bf_x,P_Cf_x$.
   Use $a$ times their averages since they already have scale 100.
   In particular the first six incidence columns are
   $f_x,H,S_C(x),P_B f_x,P_C f_x,P_C H$. If both factors are projected
   onto $A$, use the projected incidence table. Thus
   $(P_AH,P_CH)$ uses entry $(1,5)$ there, counting from zero.
2. Sum over $x'\in A$ sharing at least one $B$-neighbor with $x$ for
   $U$, and sharing both for $I$. Include $x$ itself in each.
   The same-context $(x,x')$ table gives all products of $f_{x'}$
   with the eight preceding columns. In particular
   $(f_{x'},P_AH)=(f_{x'},H)$ and
   $(f_{x'},P_CH)=(P_C f_{x'},H)$. The two diagonal entries are
   sums of the corresponding masses and $(U,I)=\|I\|^2$.
   Use factor $10a(a-1)$ for distinct pairs. For $x'=x$ the products
   with $H$ and $P_AH$ are $p_x$, and those with $P_CH$ and $D$
   vanish. The common $A$ cell $I$ is orthogonal to the span of $D$.
3. For $W$ sum over $v\in C$ sharing both $B$-neighbors with $x$,
   using the $(x,v)$ table of order $(A,C,B)$ with factor $10ac$.
   This gives the state product, the diagonal, the product with $D$
   and both $(W,H)=(W,P_CH)$ and $(W,P_Bf_x)$. All other products
   vanish. Indeed the common $C$ cell is orthogonal to the span of
   $U$, and $W\subseteq D$ is disjoint from $N_C(x)$.

The same counting gives $|U|,|I|,|W|$ summed on each group of pairs.
In either group sum $100(1-9p_i)$ separately over
$\{y,z\}$ and its complement in $B$, the three parts
$I,U\setminus I,A\setminus U$, and $W,D\setminus W,C\setminus D$.
These give eight scalar slacks. Also use the Cauchy bound
$$
(m-1)\|V\|^2 - 8(P_A V,P_C V)\ge0
$$
for $V=H$ and $V=\psi-H$ with $m=2,b-2$, respectively.
Indeed $2P_A+2P_C-1$ takes each $B$ event vector to one of the
same norm, so its squared norm on a sum of $m$ such events is at most
$m\|V\|^2$.

## Reproduction

Use `joint_two_cells.apply(s)` after `joint.extend`. On the screened
degree-two-to-four domain there are nine union-size groups in total.
The test adds 18 blocks and 180 scalar rows without any new moment
variables. This is a necessary condition, with no numerical or exact
exclusion asserted.

Run `python3 -B -S control_two_cells.py` from the directory of the
joint scripts. The [control](control_two_cells.py) uses the three
labelled maximal supports of the [first control](control_triples_two.py)
and both physical permutations at each size order. It feeds exact
formal incidence and pair entries, then constructs the matched and
unmatched Grams directly from labelled unordered pairs. Its 2,321
comparisons cover 44 matched and 103 unmatched occurrences across
11 groups in three examples. The signed-flow forms are indefinite.
They test the identities, including both Cauchy expansions, without
providing realizations.
