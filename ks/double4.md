# Two supports of four in arbitrary dimension

**Proposition (computer-assisted).** Suppose four disjoint orthonormal
bases have all cross-basis support sizes at least four. If some ray has
two supports of size four then their union admits a KS colouring.
Together with [the dimension-seven reduction](seven.md) and
[the support-three result](support3/README.md), this excludes dimension seven.

The proof uses the real part of a complex Gram matrix. All eliminations
in the finite check are exact. The search for separating matrices uses
floating point, then verifies each proposed separation over the integers.

## The local rows

Assume no colouring exists. Take a unit ray $w$ of the fourth cover $D$.
Write $A,B,C$ for the sets of rays in the first three covers seeing $w$,
where $|A|=|B|=4$. A prime denotes the rest of the same cover.
Use $f_x=P_xw$, $p_x=\|f_x\|^2$, and $f(S)=\sum_{x\in S} f_x$.
Each of $A,B,C$ expands $w$. The bipartite graph $L$ on $A,B$ records
**nonzero** overlaps. It has no isolated vertices. Each connected
component has at least two vertices on each side. Indeed the two partial
sums of $f_x$ agree on that component, by orthogonality between components.
A singleton side would thus have support at most three in the other cover.

For each contained basis missing $w$, retain just the rays seeing it.
Write the result as $s\cup K_s$ with $s\subseteq A\cup B$ and $K_s\subseteq C$.
The row $s$ contains no edge. For $c\in C$ let $m_c$ be the set of its
neighbours in $A\cup B$, nonempty on each side. Put
$h_s(m)=1_{s\cap m\ne\varnothing}$. Then
$$
 K_s=\{c:h_s(m_c)=0\},\qquad
 f(s)=\sum_{c\in C}h_s(m_c) f_c .
$$
Indeed $c$ sees a term of any expansion of $w$ into orthogonal rays.
If $c$ misses $s$, the only possible such term is $c$ itself.
Apart from the full rows $A,B$, a nonempty row with $K_s=\varnothing$
must have two members of each side. The equations
$f(A\setminus s)=f(B\cap s)$ and $f(B\setminus s)=f(A\cap s)$
would otherwise express a singleton on at most three rays.

Choose a maximal independent list of the eight-coordinate indicator
rows starting with $A,B$, and write $R$ for their matrix. Thus there
are at most six further rows. Let $h(m)$ list the bits $h_s(m)$ on
these rows. If $e\subseteq m_c$ is an edge of $L$ with $h(e)=h(m_c)$,
then $w,c$ and the endpoints of $e$ give a colouring. Indeed $h_s(e)$
is the sum of the two endpoint indicators, and $h_s(m_c)$ is the
coefficient of $f_c$ in $f(s)$. Both respect row dependencies, the latter
because the $f_c$ are independent. Their equality on every row says
exactly that each remaining basis is hit once.

## An eight-dimensional separation test

Denote by $M$ the real Gram matrix of the eight vectors $f_x$ on $A,B$.
Writing $e$ also for an edge indicator, we have
$$
 M=\sum_{e=xy\in L} z_e ee^T,\qquad
 z_e=\operatorname{Re}\langle f_x,f_y\rangle .
$$
This holds on the diagonal since the incident entries sum to $p_x$.
For each remaining candidate mask $m$ put
$$
 U_m=\{v\in\mathbb R^8:\operatorname{supp}v\subseteq m,
                  \ Rv\in\operatorname{span} h(m)\}.
$$
Equivalently each row gives $\sum_{i\in s}v_i=h_s(m)\sum_{i\in A}v_i$.
In particular, for an actual $c$, the complex coefficients
$P_cf_i=v_i f_c$ have real and imaginary parts in $U_{m_c}$.
Their sum on $A$ is one, and their support is exactly $m_c$.
Consequently we may discard a mask if any of the indicated coordinates
or the sum on $A$ vanishes identically on $U_m$.

Project the eight vectors onto each $c\in C$ and onto the orthogonal
complement of their span. This writes $M$ as a sum of real positive
semidefinite matrices, of ranges in the corresponding $U_{m_c}$ and in
$\ker R$, respectively. For the last summand use the row equations for
$f(s)$. Therefore it suffices to find a real symmetric matrix $T$ with
$$
 e^TTe=0\quad(e\in L),\qquad
 T\text{ positive definite on }\ker R\text{ and on each remaining }U_m.
$$
Indeed the two formulas for $M$ then give $\operatorname{tr}(TM)=0$
and $\operatorname{tr}(TM)>0$, since $M$ is nonzero.

## Exhaustion

The single file [double4.cpp](double4.cpp) enumerates the $4\times4$
graphs up to row and column permutations and transposition. It tests
independent row families in a fixed order. The following shortcuts
are used.

* For any two actual rows $s,t$, if $m\cap s$ and $m\cap t$ are both nonempty
  they cannot differ by just one element. Subtract the two equations
  for the coefficients of $f_c$. This comparison uses actual rows.
  The code represents a constant-one bit by 255 for some tests.
  That mask is the union of two rows, so this particular comparison
  skips it and uses the two separate rows instead. Also $(h_s(m),h_t(m))$ must occur on
  an edge. In fact
  $$
    \sum_c p_c h_s(m_c)h_t(m_c)=\sum_e z_e h_s(e)h_t(e)
  $$
  by taking the real inner product of $f(s),f(t)$. The same identity
  holds for either bit replaced by its complement, using the full row.
* For every $x\in A\cup B$ some mask contains $x$. More precisely
  consider $\delta=h_s-h_t$, allowing the constant zero and one functions here.
  The code represents these constants by 0 and 255, excluding 255
  from the one-element difference test.
  If $\delta$ on incident edges is constant nonzero or nonzero on
  exactly one, some mask containing $x$ has $\delta(m)\ne0$.
  Indeed taking the **complex** inner product with $f_x$ gives
  $$
    \sum_{e=xy}\langle f_x,f_y\rangle\delta(e)
    =\sum_c\langle f_x,f_c\rangle\delta(m_c),
  $$
  whose left side is then nonzero. The row-side sum for an endpoint
  belonging to a row uses $\sum_{y\sim x}\langle f_x,f_y\rangle=p_x$.
* For each edge $e$ record the union of the selected rows missing it.
  A mask containing $e$ and disjoint from that union would colour the
  selected rows. For pruning all descendants, enlarge this union by
  every still available row missing $e$. This discards only masks that
  cannot survive any extension. All mask requirements above can be
  checked on this enlarged list of possibilities.

The code uses bits $1,2,4,8$ for $a_1,a_2,a_3,a_*$ and $16,32,64,128$
for $t,b_1,b_2,b_3$. Rank modulo $1009$ is exact after quotienting by
the full rows. Each part uses the three differences from its fourth
entry. The resulting minors have modulus at most $6^3$ by Hadamard.
The subspaces are computed by integer elimination. The matrix check uses
positive leading minors on an integer basis of each subspace. Arithmetic
bounds are checked in the code. Run with a C++20 compiler supporting
128-bit integers. Run from the repository root.

~~~sh
g++ -O3 -std=c++20 ks/double4.cpp -o /tmp/double4 && /tmp/double4
~~~

The run visits 23,437,991 families on 96 graphs. Of 1,123,319 separator
tests, twelve families reach the exception check. That check verifies
the following necessary descriptions directly, up to swapping the
two covers. No conclusion relies on failure of a numerical search.

## The two exceptions

In both cases $a_i$ sees just $b_i,t$ among $B$, and $a_*$ sees all
$b_i$ and possibly $t$. The three rows $s_i=\{a_i,b_j,b_k\}$ occur,
where $\{i,j,k\}=\{1,2,3\}$. Write $K_i=K_{s_i}$. Thus
$$
 f(K_i)=f_t+f_{b_i}-f_{a_i},\qquad
 \sum_i f(K_i)=2f_t+f_{a_*}.
$$

**First case.** Every mask belongs to the table below. Indices may
be permuted simultaneously. The coefficient $\alpha$ is defined by
$P_c f_{a_*}=\alpha f_c$. The values follow by projecting the displayed
equations and $f(A)=f(B)=w$ onto $c$.

| Mask | $\alpha$ |
|---|---:|
| $a_*,t$ | 1 |
| $a_i,a_j,a_*,t$ | $-1$ |
| $A\cup\{t\}$ | $-2$ |
| $a_j,a_k,t,b_i$ | 0 |
| $a_i,a_*,t,b_j,b_k$ | 2 |
| $a_*,t,b_1,b_2,b_3$ | 1 |

By Bessel, $\sum_c p_c\alpha_c^2\le p_{a_*}=\sum_c p_c\alpha_c$.
Hence every coefficient is zero or one and equality holds. Let
$G_i$ consist of rays of type $a_j,a_k,t,b_i$, and $U$ of rays of type
$a_*,t$. Then $K_i=G_i\cup U$. The equality case of Bessel gives
$f_{a_*}=f(H)$, where $H=C\setminus\bigcup_i G_i$.

**Second case.** Now the singleton row $\{a_*\}$ occurs. Every mask is of
type $G_i$ above, of type $U$, or contains $a_*$ and meets all three
rows $s_i$. Thus again $K_i=G_i\cup U$, and the singleton row gives
$f_{a_*}=f(H)$ with exactly the same definition of $H$.

## Consistency of the three completions

In both cases put $u=f(U)$ and $g_i=f(G_i)$. The row equations and
$\sum_i g_i=w-f_{a_*}$ give
$$
 f_t=w/2-f_{a_*}+3u/2,\qquad
 g_i=f_t+f_{b_i}-f_{a_i}-u .
$$

Choose an actual contained basis $T_i$ giving row $s_i$, and project
$f_t$ onto its positive part $s_i\cup G_i\cup U$. The terms along
$a_i,G_i,U$ are $f_{a_i}/2,g_i/2,u$, respectively, by the first
formula. The two other $B$ terms vanish. The residual is therefore
$$
 d_i=f_t-u-(f_{a_i}+g_i)/2=(f_t-u-f_{b_i})/2 .
$$
It is expanded on the zero-weight rays of $T_i$. Those in $A'$ miss
$t$ by the first formula, since they miss $w,a_*$ and all of $U$.
Those in $B'$ miss $t$ directly. Those in $C'$ miss $t$ since
$f_{a_*}=f(H)$ puts $f_t$ in the span of $C$.

Thus $d_i$ is expanded entirely on rays of $D'$ in $T_i$. A ray of
$D'$ common to $T_i,T_j$ for $i\ne j$ misses $b_1,b_2,b_3$ and $w$,
hence also $t$. The two expansions consequently have disjoint support
in one orthonormal basis, so $d_i\perp d_j$. Yet the displayed formula
gives
$$
 \langle d_i,d_j\rangle=\|f_t-u\|^2/4>0 .
$$
Indeed $U$ misses every $b_l$ and every $a_l$, whereas $t$ sees
every $a_l$. This contradiction proves the proposition.
