# Four-projector sums can vanish at every triple

Write $P_a=|a\rangle\langle a|$ for a ray projector. A contact is a
nonzero inner product. Denote by $\mathcal T$ the transversals of four
orthonormal bases with all six contacts. The cyclic amplitude in order
$A,B,C,D$ is
$$
 L(a,b,c,d)=\operatorname{tr}(P_aP_bP_cP_d)
 =\langle a|b\rangle\langle b|c\rangle
  \langle c|d\rangle\langle d|a\rangle .
$$

**Proposition.** Over either the complex or the real numbers there are
four disjoint bases in finite dimension with $\mathcal T$ nonempty and every member of
$\mathcal T$ a KS colouring, for which
$$
 \boxed{\quad\sum_{d:(a,b,c,d)\in\mathcal T} L(a,b,c,d)=0\quad}
$$
for **every** fixed triple. This holds simultaneously for every cyclic
order and every choice of which label to sum out. These are complex
zeros, before taking real parts.

Consequently any linear combination of these amplitudes on $\mathcal T$
with coefficients that are sums of functions of at most three labels
also vanishes. This includes the scalar sum in
[§5.21(c)](../RESULTS.md#521-a-general-proof-thresholds-an-exact-identity-and-what-a-proof-must-use)
and sums with a specified root or pair. Every individual summand on
$\mathcal T$ is nonzero. The result leaves open arguments using
[full path matrices](shared_paths.md), nonlinear expressions and
constraints on tuples outside $\mathcal T$.

The seed below has dimension eight. The final example is very large.
Its purpose is to test a proposed universal proof.

## 1. Three fixed bases

Take the standard basis $B$ of $\mathbb C^2\otimes\mathbb C^4$, writing
$b=e_k\otimes e_i$ with $k\in\{0,1\}$ and $i\in\mathbb F_2^2$.
In $A$ replace $e_i$ in each $k$ block by the four normalized Walsh
vectors, with coordinates $(-1)^{u\cdot i}/2$.

Let $\ell_0=(1,0)$ and $\ell_1=(0,1)$, and
$f_h=(e_0+(-1)^h e_1)/\sqrt2$. For $h=0,1$ take the two unordered
pairs $i,j$ with $i+j=\ell_h$. Include in $C$ both vectors
$$
 f_h\otimes(e_i\pm e_j)/\sqrt2
$$
for each such pair. Each matching supplies a basis of
$f_h\otimes\mathbb C^4$, so $C$ is an orthonormal basis.

For each $b$ there are four neighbours in $A$ and four in $C$.
The bipartite contact graph on these neighbours is 2-regular on both
sides. For a given Walsh vector exactly one of the two signs works
for each matching, and each sign works for two Walsh vectors.
For a contacting triple $a,b,c$, the terms in $\langle c|a\rangle$
at coordinates $(k,i),(k,j)$ are equal.

## 2. A positive operator controlling the missing fourth label

Let $0<\gamma<1$. For each $b=e_k\otimes e_i$ construct $T_b$
with kernel exactly the line of $b$. For $j=i+\ell_h$ put
$s=(-1)^h$ and on the ordered coordinates
$x=e_k\otimes e_j$, $x'=e_{1-k}\otimes e_j$ use the block
$$
 \begin{pmatrix}
 1 & s(-1-2\mathrm i\gamma)\\
 s(-1+2\mathrm i\gamma) & 6
 \end{pmatrix}.
$$
Use zero on $b$ and identity on the other three coordinates.
The two blocks have determinant $5-4\gamma^2>0$. Thus $T_b$ is
positive definite on $b^\perp$ with trace 17. For every contacting
triple,
$$
 \langle c|T_b|a\rangle=\mathrm i\gamma\langle c|a\rangle.   \tag{1}
$$
Indeed $T_b$ kills the contribution at $b$, and the $c$ component
on the displayed block is proportional to $x+s x'$. The first
column pairs with $(1,s)$ to give $2\mathrm i\gamma$, multiplying
the other half of $\langle c|a\rangle$.

## 3. Averaging over fourth bases

For each $b$ write $T_b/17$ as an equal mixture of seven unit ray
projectors in $b^\perp$. To see this, let $(\lambda_j,v_j)$ be the
seven positive eigenpairs of $T_b$. Use the unit vectors
$$
 u_l=\sum_{j=0}^6 \sqrt{\lambda_j/17}\,e^{\mathrm i\theta_j}
          e^{2\pi\mathrm i jl/7} v_j,\qquad 0\le l<7 .
$$
Averaging cancels the off-diagonal terms. Choose the phases so that
each $u_l$ contacts every ray of $A,B,C$ except $b$, and is parallel
to none. This is possible since every other ray has nonzero projection
onto $b^\perp$. Each forbidden equality is a proper exceptional set of
measure zero. Complete each $u_l$ separately to a generic orthonormal
basis $D$ so that the only cross zero involving $D$ is $u_l\perp b$.
Indeed every earlier ray has nonzero projection onto $u_l^\perp$.

Choose uniformly among these $8\cdot7=56$ bases. For any **fixed**
$b\in B$, let $Q_D^b$ project onto the span of its neighbours in $D$.
The seven bases built for this $b$ omit one direction each, and
the other 49 omit none. Hence
$$
 \mathbb E_D Q_D^b=I-T_b/136 .
$$
For each contacting triple the condition on $d$ in the proposition
reduces to $d\sim b$. Thus by (1)
$$
 \mathbb E_D \sum_{d:(a,b,c,d)\in\mathcal T} L(a,b,c,d)
 =(1-\mathrm i\gamma/136)\operatorname{tr}(P_aP_bP_c).        \tag{2}
$$
The three fixed bases are real, so conjugating the fourth bases
conjugates the multiplier.

Every one of these systems has a probability distribution giving
positive mass to every contact transversal and uniform marginals on
each basis. Sample $b$ uniformly, then sample uniformly one of the
eight contacting $(a,c)$ pairs in its neighbourhood. Regularity gives
uniform conditionals on each side, and every $a$ and $c$ sees four
$b$'s. Independently conditional on $b$, sample $d$ using a uniform
allowed perfect matching of $B$ to $D$. With just one forbidden edge,
each allowed edge belongs to some such matching. This gives the
claimed distribution.

## 4. Turn the average into one system of four bases

Use $n=256$ and $\gamma=136\tan(\pi/512)$. This is in $(0,1)$ since
$\tan t\le 2t/\sqrt3$ for $0\le t\le\pi/6$. Take $n$ tensor factors,
choosing the fourth basis independently in each. Also take the family
with every fourth basis conjugated. The first three product bases
$A_*,B_*,C_*$ are identical across the two families. Contact is
coordinatewise and amplitudes multiply, so averaging (2) over the
combined list gives multiplier
$$
 \tfrac12\left((1-\mathrm i\gamma/136)^n+
               (1+\mathrm i\gamma/136)^n\right)=0
$$
on **each** specified product triple. The two arguments after
exponentiation are $-\pi/2$ and $\pi/2$.

Write the list of fourth product bases as $D_l$, $0\le l<L$,
where $L=2\cdot56^n$. In $\mathbb C^L\otimes(\mathbb C^8)^{\otimes n}$
use the following four bases, with $g_t$ the Fourier basis of
$\mathbb C^L$.
$$
 \{g_t\otimes a:a\in A_*,\,0\le t<L\},\quad
 \{g_t\otimes b:b\in B_*,\,0\le t<L\},\quad
 \{g_t\otimes c:c\in C_*,\,0\le t<L\},\quad
 \bigcup_l e_l\otimes D_l .
$$
A contacting triple in the first three bases has a common Fourier
label $t$. In its cycle with a fourth ray from block $l$, the extra
factor is $|\langle e_l|g_t\rangle|^2=1/L$. Summing out the fourth ray
therefore gives precisely the zero average just proved. The
full-support uniform-marginal distribution survives. Choose $l$ and
$t$ independently and uniformly, then use the product distribution
in block $l$.

## 5. All orders and all bases

Take a tensor product of relabellings of the system in step 4, one
for each choice of omitted label and each cyclic order up to reversal
(12 factors suffice). In each requested sum, one factor is zero by
step 4 or its complex conjugate. All sums factor because contacts
and ray choices are coordinatewise. Disjointness persists, and the
product distribution has uniform marginals and full support on
$\mathcal T$.

Finally any orthonormal basis in this union is hit at most once by
a contact transversal, and its expected number of hits is exactly
one by uniform marginals. Full support makes every transversal a
colouring, including in the presence of any internal bases. This
proves the complex case.

## 6. The same cancellation over the reals

For any contacting triple put $Q=\sum_{d:(a,b,c,d)\in\mathcal T}P_d$.
Since $\langle a|b\rangle\langle b|c\rangle\ne0$, the complex zero
in the proposition gives $\langle c|Q|a\rangle=0$. In particular
$P_c Q P_a=0$ as an operator.

Regard the complex space as a real space of twice the dimension.
Replace each ray $v$ by a real orthonormal pair spanning its complex
line, using $e^{\mathrm i\theta_v}v$ and $\mathrm i e^{\mathrm i\theta_v}v$.
For generic independent phases all four real inner products across
each original contact are nonzero. This only requires avoiding
finitely many phase differences. Original orthogonal pairs stay
orthogonal. Hence all four real bases have the same contact pattern
with each vertex doubled. Choose one of the two copies independently
and uniformly for each selected ray to retain the full-support
uniform-marginal distribution.

For a fixed lifted triple its completing rays are exactly both copies
of each old completion. Their real projector sum is the real operator
underlying $Q$. The identity $P_c Q P_a=0$ makes every matrix element
between the two corresponding real planes zero. This proves the
real assertion as well.

The [exact check](cycle_cancellation.py) verifies the eight-dimensional
bases, the support counts and (1) symbolically. The generic choices,
averaging and tensor argument above prove existence without constructing
the large final matrices.
