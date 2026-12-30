# A complementary pair is necessary at six bases

Consider four disjoint covers in dimension nine and six further
contained bases. Label a ray by the set of further bases containing
it. Assume that no transversal hits all six, and at least one ray
has three labels. Then there are **two nonorthogonal rays carrying
complementary triples of labels**. Their inner product has modulus
at most $1/3$ by the overlap bound in [README.md](README.md).

Any ray with at least four labels would suffice by the two-basis
theorem. Thus all rays have at most three labels. Write $O,L,D,T$
for the sums of projections of rays carrying zero, one, two or three
labels respectively. Then
$$
 O+L+D+T=4I,\qquad L+2D+3T=6I,
$$
so that
$$
 D+2T=2I+O,\qquad L+2O=2I+T. \tag{1}
$$
Suppose there is no nonorthogonal pair of triply used rays. This
means $T$ is a projection. In particular $O\preceq I+T/2$.

## Local inequalities

Fix a triply used ray $x$ and put $W=P_x$. Retain the rays in the
other covers seeing $x$. Use group codes $0,1,7$ for the omitted,
single and double groups in each cover. No triple group is needed.
Write $B,S,H$ for the retained sums in these three categories.
Then $H$ is a projection, since any two retained doubles share one
of the three labels missing $x$. Equation (1) gives
$$
 Ox=Bx=Hx,\qquad 3I-2B-S\succeq 0.
$$
Here and below $x$ also denotes a unit representative. In particular
$\langle x,(O^2-O)x\rangle=0$.

Any transversal through $x$ uses at most two further labels. Thus
a triple of retained groups from different covers whose membership
counts sum to at least three has zero product trace.

There is also a bound $|\langle x,y\rangle|\le 3/7$ for each
retained double $y$. Let $j$ be the remaining label. The common
neighbours of $x,y$ in the two remaining covers consist of rays
carrying only $j$ and rays carrying no label. Denote the two sums
by $U,V$. Then $U$ is a projection and $UV=0$, since a contact
between the sets would give the forbidden transversal. Also
$V\preceq O\preceq 3I/2$. Consequently $0\preceq A=U+2V/3\preceq I$.
Writing $s=\langle x,y\rangle$, expansion in row $j$ and then in
both covers gives
$$
 \langle x,Uy\rangle=\langle x,Vy\rangle=s.
$$
Hence $\langle x,(2A-I)y\rangle=7s/3$ and the bound follows.
In particular any retained double group $P$ satisfies
$\operatorname{tr}P\ge 5\operatorname{tr}(WP)$.

The [integer checker](check.py) in mode **triple** uses the three
cover rows, the equality $(H-B)W=0$ and the constraints just proved.
The extra operators are $H,I-H$ and $3I-2B-S$. The last is positive
semidefinite, which suffices for both types of inequalities in
the checker. In the Gram representation one uses $Q^{1/2}XR^{1/2}$
for positive $Q,R$, and $\operatorname{tr}(QPRP)\ge 0$ for
self-adjoint $P$. The traced moments themselves still use only
the original projections, so the rounding bound is unchanged.

Put $h_x=\langle x,Hx\rangle$ and $f_x=\operatorname{tr}(B^2-B)$.
The tests in dimension nine exclude

| Test | Additional conditions excluded |
|---|---|
| lowh | $h_x\le 2/3$ |
| lowO | $f_x\le 3/8$ and $\operatorname{tr} B\le 4$ |
| highO | $f_x\le 3/8$ and $\operatorname{tr} B\ge 5$ |

After cover averaging these quantities are three times the moment
of $(7,24)$, six times that of $(0,8)$, and three times that of
$(0)$, respectively. Since $\operatorname{tr} B$ is an integer,
$$
 h_x>2/3,\qquad F=\operatorname{tr}(O^2-O)\ge f_x>3/8. \tag{2}
$$
The inequality $F\ge f_x$ holds term by term on expanding both
as sums of squared overlaps over ordered pairs of distinct rays.

## A global bound

Set $t=\operatorname{rank}T$, $R=I-T$, $K=TOR$, $C=ROR$.
From $0\preceq O\preceq I+T/2$ one obtains
$$
 O(I-T/3)O\preceq O.
$$
Indeed $(I+T/2)^{-1}=I-T/3$, and the positive contraction
$(I+T/2)^{-1/2}O(I+T/2)^{-1/2}$ dominates its square.
The local identity $\langle x,(O^2-O)x\rangle=0$ at every
triply used ray shows that $\operatorname{tr}T(O^2-O)=0$.
Consequently
$$
 F=\operatorname{tr}R(O^2-O)
 \le \tfrac13\|K\|_{\rm HS}^2,\qquad
 F=\|K\|_{\rm HS}^2-\operatorname{tr}(C-C^2).
$$
Hence $2F\le\operatorname{tr}(C-C^2)\le(9-t)/4$.
For $t\ge 6$ this contradicts (2). For $1\le t\le5$ use
$\operatorname{tr}TO^2=\operatorname{tr}TO$ again to obtain
$$
 3F\le\|K\|_{\rm HS}^2
  =\operatorname{tr}(TOT-(TOT)^2)
  \le\sum_x h_x(1-h_x)<2t/9.
$$
The sum runs over the triply used rays, an orthonormal basis of the
range of $T$, and $\langle x,Ox\rangle=h_x$. This gives
$F<10/27<3/8$, the final contradiction. $\square$
