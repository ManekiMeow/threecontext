# Four real orthonormal bases with no nonorthogonal transversal

**Theorem.** There is a Kochen–Specker set of **256 distinct real rays
in dimension 64**, partitioned into four orthonormal bases.
The graph joining nonorthogonal rays has no $K_4$.

Consequently four covering bases suffice, and the [three-cover
bound](#4-why-four-is-the-minimum) makes four optimal. The [dimension bounds](dimension.md) show that 64 is optimal for real Walsh
bases with arbitrary coordinate signs. The unrestricted minimum is open.

## 1. Four bases

Write $V=\mathbb F_2^3$, with binary addition, dot product and coordinatewise
product $\odot$. Let $e_k$ be its $k$th coordinate vector. Put
$$
 \pi(u)=(u_1+u_2,\ u_2+u_3,\ u_1u_2+u_2u_3+u_3u_1).
$$
Two facts about this map do all the work.

1. It is a permutation. The first two outputs determine $u$ up to
   adding $111$, and this addition flips the last output.
2. With $\Delta_k\pi(u)=\pi(u+e_k)+\pi(u)$ we have
   $\Delta_1\pi(u)+\Delta_2\pi(u)+\Delta_3\pi(u)=0$ for every $u$.
   Indeed the differences are
   $$(1,0,u_2+u_3),\quad (1,1,u_1+u_3),\quad (0,1,u_1+u_2).$$

Index the four bases by the even-weight masks
$$
 \mathcal M=\{000,110,101,011\},\qquad \eta_m=\mathbf 1_{\{m=000\}}.
$$
For each $m$ take the 64 vectors labelled by $a,b\in V$. Their real
coordinates, indexed by $x,u\in V$, are
$$
 \boxed{\displaystyle
 v_{m,a,b}(x,u)=\frac18\,(-1)^{
 a\cdot x+b\cdot\pi(u)+x\cdot(m\odot u)+\eta_m u_1}.}              \tag{1}
$$
The exponent is evaluated modulo two. For fixed $m$ the final two
terms apply the same sign at each coordinate to every vector in the
basis. Removing these signs and permuting $u$ by $\pi$ gives the
normalized Walsh basis on $V\times V$. This proves orthonormality.

## 2. What a nonzero overlap requires

Choose one vector from each basis, with labels $a_m,b_m$.
Write $v_m$ for the chosen vector. For $m\ne n$, summing over $x$
in (1) gives
$$
 \langle v_m,v_n\rangle
  =\frac18\sum_{\substack{u\in V\\(m+n)\odot u=a_m+a_n}}
    (-1)^{(b_m+b_n)\cdot\pi(u)+(\eta_m+\eta_n)u_1}.                \tag{2}
$$
Indeed, the sum of a binary character over the eight $x$ is eight
when its coefficient is zero and vanishes otherwise.

Two distinct masks differ in two coordinates. Call their unique
coordinate of agreement $k$. The sum in (2) is empty or has two
terms, differing in the bit $u_k$. Thus all cross overlaps lie in
$\{0,\pm1/4\}$ and all 256 rays are distinct.

Suppose all six overlaps are nonzero. For each coordinate $k$,
the bit $a_{m,k}$ must be equal for the two masks having $m_k=0$,
and likewise for the two having $m_k=1$. Hence there are common
$c,r\in V$ with
$$
 a_m=c+m\odot r\qquad(m\in\mathcal M).
$$
Explicitly, $c_k$ is the value for $m_k=0$ and $r_k$ is the sum
of the two values. This makes the two contributing inputs in (2)
**the same $r$ and its neighbour $r+e_k$** for every pair with
coordinate of agreement $k$.

## 3. Six equations contradict one another

The two signs in (2) must agree or the overlap is zero. This requires
$$
 (b_m+b_n)\cdot\Delta_k\pi(r)
      =(\eta_m+\eta_n)\mathbf1_{\{k=1\}}.                          \tag{3}
$$

| Coordinate of agreement | Pairs of masks | Right sides |
|---:|---|---|
| 1 | $000,011$ and $110,101$ | $1,0$ |
| 2 | $000,101$ and $110,011$ | $0,0$ |
| 3 | $000,110$ and $101,011$ | $0,0$ |

Add all six equations modulo two. Each mask occurs exactly once
for each $k$, so the coefficient of every $b_m$ is
$\Delta_1\pi(r)+\Delta_2\pi(r)+\Delta_3\pi(r)=0$. Only the pair
$000,011$ contributes on the right. This gives **$0=1$**.

A KS colouring would select exactly one ray from each of the four
bases, with no two selected rays orthogonal. We have ruled out every
such choice. This proves the theorem without any need to enumerate
internal bases. The argument works unchanged in $\mathbb C^{64}$.

## 4. Why four is the minimum

For completeness, take any three orthonormal bases $A,B,C$ in any
dimension and fix $w\in A$. Give each $b\in B$ weight
$|\langle w,b\rangle|^2$ and each $c\in C$ weight
$|\langle w,c\rangle|^2$. For any $S\subseteq B$ let $N(S)$
consist of the $C$ vectors contacting at least one member of $S$.
Then $\operatorname{span}S\subseteq\operatorname{span}N(S)$, so
the total weight on $S$ is at most that on $N(S)$. The weighted
Hall theorem gives a probability distribution on contacting
pairs $b,c$ with exactly those marginals.

Select $w,b,c$. Almost surely these are pairwise nonorthogonal.
If a ray belongs to more than one basis, selecting it forces the
same choice in each basis containing it. Every ray in the union is
therefore selected with its Born probability in state $w$. The number
of selected distinct rays in any internal basis is at most one, with
expectation one. Thus all bases are hit almost surely. This gives
a colouring. Incomplete orthogonal covers can first be completed to
bases and the colouring restricted to the original rays.

## 5. Consequences and verification

* Taking orthogonal direct sums gives examples in every positive
  multiple of dimension 64. A contacting transversal would have
  to lie in a single summand.
* Each ray contacts 16 vectors in each of the other three bases,
  since the squared overlaps sum to one. Its 48 neighbours give
  a three-context GHZ paradox in that state. The minimum size of
  a three-context paradox is a separate problem.
* The rank-constrained shared path conjecture
  is false. Use the actual projectors $P_v=vv^T$ and ordinary trace.
  Opposite repeats factor and the path matrix at $v,w$ is the outer
  product of the real scalars $v^TW_iw$, hence has rank at most one.
  For any allowed endpoints $Q,R$, including clique remainders,
  $\operatorname{tr}(Q f R f)=\|QfR\|_F^2\ge0$ for real symmetric $f$.
  Every orthogonal 64-clique resolves the identity.
* For the orthogonality graph $G$, $\xi_{\mathbb C}(G)=64$ since
  a 64-clique gives the lower bound and (1) realizes equality. This
  refutes a strict dimension gap for all uncolourable four-cover graphs.
* [A second construction](route_b.md) uses three copies of this one
  to give a Route B example in dimension 192. It has transversals,
  all missing one specified internal basis.

Run the independent [integer check](verify.py) with Python 3.10 or
later. It constructs the full Gram matrix directly, checks all pairs
of rays and counts all contacting transversals. No external packages
are needed. The optional export writes the signed coordinates, Gram
numerators and list of contacts. In the CSVs each bit string is in
coordinate order, so the first coordinate is the **leftmost** bit.
The sign rows are $8v$ and the Gram numerators are $64\langle v,w\rangle$.

~~~sh
python3 ks/four64/verify.py --export four64-data
python3 ks/four64/verify_b.py --export four64-data
~~~

For Route B the coordinate rows are unnormalized integers. Divide each
row by the square root of the squared norm column for unit length.
The corresponding Gram table uses the unnormalized rows. The marked
column identifies the blocking basis.

To typeset the three-page note, enter the `paper` directory and run
`python3 matchings.py` with ReportLab installed, followed by
`pdflatex four-bases.tex` twice.
