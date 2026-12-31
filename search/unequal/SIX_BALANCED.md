# Three companions of a six between tens

[Integer checker](six_balanced.py) · [Certificates](six_balanced.json.gz)

**Theorem.** In any positive three-context GHZ realization take two
tens $A,T$ and a third context $B$ of arbitrary size. Work in any
triangle-free extension, over either field and in any dimension.
Suppose $z\in A$ has a list $Q=N_T(z)$ of size six. Call another
event in $A$ a companion if its $T$-list lies in $Q$ and has size
at least three.

Let $S$ consist of $z$ and all its companions. **There are at most
three companions.** If there are three, label them $c_1,c_2,c_3$.
The six columns can be labeled $u_1,u_2,u_3,w_1,w_2,w_3$ so that
$$
 N_T(c_i)=\{u_i,w_j,w_k\},\qquad \{i,j,k\}=\{1,2,3\}.
$$
Thus the six nonempty proper subsets of the three companions occur
once each as column lists within the companions. Moreover
$$
 p(S)<7/20.
$$

In a maximal extension with all directed degrees at least three, $S$
is exactly the set of rows seeing all of $Z=N_B(z)$, including $z$.
Indeed a row with $T$-list inside $Q$ cannot share a $T$-neighbor with
any member of $Z$, so it must see all of $Z$. Conversely, if it sees
all of $Z$, each member of its $T$-list misses $Z$ and must see $z$
by maximality.
For $(10,10,11)$, [the six-between-tens result](SIX_ACROSS.md) gives
$|Z|=3$. The theorem supplies necessary conditions when $|S|=4$.

## How two companions can meet

The [invertibility of the adjacency matrix](TT_SIGN_RANK.md) makes the
lists distinct. Each companion therefore sees three, four or five
columns. The lists of the companions are incomparable. Otherwise those
of two companions and $z$ form a chain, forcing their combined mass
times nine below $9\cdot17/75=2.04$ by the [chain bound](CHAIN.md).
The [seven-row inequality](SEVEN_ROW_STRICT.md) on the seven remaining
rows puts the same quantity above $2.0591$.

Two disjoint companion lists would partition $Q$ into triples, so the
two rows would sum to the row of $z$, again violating invertibility.
For an intersection of size $h\ge3$, let $a\ge b$ be the two private
counts. Incomparability gives $b\ge1$ and $a+b+h\le6$. Hence the
counts within $Q$ for neither, first only, second only and both are
$$
 (1,1,1,3),\quad(0,2,1,3),\quad(0,1,1,4).
$$
All three are excluded by the integer tests below. The first two use
the unconditional certificates for masks `41010103` and `40020103` in
[the three-by-three calculation](THREE_BY_THREE.md), the last the
certificate for `40010104` in [the three-by-four calculation](THREE_BY_FOUR.md).
The checker includes these multipliers directly. **Any two companions
therefore meet in one or two columns.**

## The four marked rows

Choose any three companions. Write $L_i=N_T(c_i)$, $d_i=|L_i|$,
$b_i=|L_j\cap L_k|$ for the other two indices, and
$h=|L_1\cap L_2\cap L_3|$. The three pairs $(d_i,b_i)$ can be put in
decreasing lexicographic order by relabeling the companions. The
multiplicities of column lists within $Q$ are then determined.
For $\{i,j,k\}=\{1,2,3\}$ they satisfy
$$
\begin{aligned}
 n_{123}&=h, & n_{jk}&=b_i-h,\\
 n_i&=d_i-b_j-b_k+h, & n_{\varnothing}&=6-\sum_i d_i+\sum_i b_i-h .
\end{aligned}
$$
Use $3\le d_i\le5$, $1\le b_i\le2$ and $0\le h\le\min_i b_i$,
retaining nonnegative multiplicities. Three lists of size four
would have pairwise disjoint two-element complements in $Q$, since
the intersections are at most two. The three rows would sum to twice
the row of $z$, impossible by invertibility. Removing this possibility
leaves the following table.

| Sizes of the three lists | Profiles | Excluded outright |
| --- | ---: | ---: |
| 5, 3, 3 | 2 | 2 |
| 4, 4, 3 | 2 | 2 |
| 4, 3, 3 | 7 | 7 |
| 3, 3, 3 | 6 | 5 |

The remaining profile has $d_i=3$, $b_i=1$ and $h=0$. This gives
the stated lists, with $u_i$ private to $c_i$ and $w_i$ common to
the other two. One further test excludes $20p(S)\ge7$.

If there were four companions, every three of them would have this
profile. No column could then meet three of the four companions.
The twelve contacts from their four triples would give exactly two
in each column of $Q$. This again produces a row sum equal to twice
the row of $z$, proving the claimed limit.

## Integer tests

Use the [projected Gram system](THREE_BY_FOUR.md#a-projected-gram-argument)
with $r=3$ marked rows for a pair of companions and $r=4$ for a triple,
always counting $z$. The certificate key gives column counts in $Q$ by
increasing binary mask on the companions. In the full mask put $z$
in the lowest bit, so a companion mask $m$ becomes $2m+1$.
The four columns outside $Q$ have full mask zero.

In each context the weighted event vectors $f_x$ are pairwise
orthogonal, sum to the unit state $\psi$, and satisfy
$\|f_x\|^2=p_x$. For a group of $m$ events in one ten let $f$ be
their sum, $t$ its projection onto the other ten and $c$ its projection
onto $B$. Use real parts of inner products after projection. The Gram
matrix of $\psi$ and these triples for the marked rows and the
nonempty column groups is positive semidefinite. The following
conditions define the check.

* Each of the three slots summed over the column groups equals $\psi$.
  Distinct group sums $f$ in the same context are orthogonal. Their
  squared norms equal their state products, which either projection
  preserves. For groups on the same side, $(t,t')=(f,t')$ and
  $(c,c')=(f,c')$.
* Between a row and a column group, $(f,f')=(t,f')=(f,t')$ and
  $(c,c')=(f,c')=(c,f')$. For a missing contact $(f,f')=0$.
  For a contact $(c,f')=0$ because the two sides share no neighbor
  in $B$.
* Impose $0\le (f,\psi)\le m/9$ and $8(t,c)\le(m-1)(f,\psi)$.
  Indeed $\|2t+2c-f\|^2=\|f\|^2+8(t,c)$. For an individual event
  $(t,c)=0$ by triangle freedom. The vector $2t+2c-f$ then has
  squared norm $p_x$ and state product $3p_x$, giving $p_x\le1/9$.
  Cauchy applied to the sum of these $m$ vectors gives the second
  bound. Use equality there for a singleton.
* On the $10-r$ unmarked rows together take the triple
  given by subtracting each marked sum from $\psi$ in its slot, and
  impose the same two upper bounds with $m=10-r$.

Only for the balanced profile `01111110` add
$20\sum_{x\in S}(f_x,\psi)-7(\psi,\psi)\ge0$.
The checker writes each product as a symmetrized matrix, multiplying
the scalar expressions by two. Each certificate combines the equality
matrices with integer multipliers
and the nonnegative expressions with nonpositive integer
multipliers. Fraction-free elimination verifies a positive definite
combination. Its pairing with the nonzero Gram matrix must be positive,
contradicting the constraints. All matrices have order at most 34.
Run `python3 -B -S six_balanced.py` from this directory to check the
coverage and the twenty certificates. The [independent expansion](audit_balanced.py)
reconstructs all 5,837 equations and inequalities as commutative
monomials and checks positive definiteness by rational LDL
factorization. Run `python3 -B -S audit_balanced.py`.

## Consequences outside the four rows

The six other events of $A$ have total deficit
$$
 \sum_{a\notin S}(1-9p_a)=9p(S)-3<3/20.
$$
Each therefore has $p_a>17/180$, above both the
[singleton cap](../../exclusions/20-single-neighbour.md) and the
[degree-two cap](SIMPLEX.md) $2209/23425$. All six have at least
three neighbors in each direction even in the actual support.
The [chain bound](CHAIN.md) precludes comparable lists among the six
in either direction, since a comparable pair would cost more than
$2/5$ in deficit. Every pair among them shares a neighbor in at least
one direction. Indeed a [far pair](../../exclusions/21-far-pairs.md)
would have $1-9p_a\ge p_b$ and $1-9p_b\ge p_a$, costing at least
$1/5$ in total deficit.
