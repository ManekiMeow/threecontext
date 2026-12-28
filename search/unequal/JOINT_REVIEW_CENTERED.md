# Centering each projection before averaging a pair

[Optional blocks](review_joint_centered.py) · [Independent controls](review_joint_centered_control.py)

The [covariance model](JOINT.md#counts-and-conditional-second-moments)
has the two diagonal mass squares on **each** ordered pair profile.
This permits centering the whole projected Gram on the physical state
for each sample, including the variability of the state coefficients
within one profile. For example, the defect columns alone give

$$
\begin{pmatrix}
p_i-9p_i^2 & \operatorname{Re}(f_j^* S^2 f_i)\\
\operatorname{Re}(f_j^* S^2 f_i) & p_j-9p_j^2
\end{pmatrix}\succeq 0.
$$

This differs from the [pair charge](JOINT_SPECTRAL.md), whose
diagonal entries are $p_i-9p_i p_j$ and $p_j-9p_i p_j$.
Both have the same determinant on a single sample. After summing,
the first matrix keeps the two conditional second moments. In particular
its trace subtracts an additional $9\sum (p_i-p_j)^2$.
The new blocks work over either field without a dimension assumption.
They require positive events and a triangle-free extension.

Write $E=I-J$, $J=\psi\psi^*$, $S=2(A+B+C)-3I-3J$,
with $A,B,C$ the full context projections. For a phased unit event
$g_i$ put $f_i=\sqrt{p_i}g_i$. Then $S\psi=0$ and
$\|S f_i\|^2=p_i-9p_i^2$ by the
[defect identity](JOINT_REVIEW_DEFECT.md).
All entries below are real parts of Hermitian products. The code
multiplies them by 100. A profile includes its indicator in every average.

## Two marks in one context

Take $i,j\in A$, $i\ne j$. Use $Ef_i,EBf_i,ECf_i$ and their counterparts
at $j$. For any two of the uncentered columns at indices $u,v$, respectively,
the ordinary marked Gram gives their inner product. Subtract $p_up_v$
since $\psi^*Xf_u=p_u$ for $X=I,B,C$. The resulting matrix is the real
Gram of all six centered columns. Taking the combination $(-1,2,2)$ at
each index gives $S f_i,S f_j$. As an optional extra, the Gram of these
last two is bounded above by $a-9$ times the Gram of $Ef_i,Ef_j$.
Indeed $AS^2 A$ is positive, kills the state, and has trace $a-9$
with $a=\operatorname{rank} A$.


## Two marks across contexts

For $i\in A,j\in B$, use $K_i=EC f_i,L_i=Sf_i$ and their counterparts
at $j$. For $q_i=\|C f_i\|^2$ the diagonal block reads

$$
\begin{pmatrix}
q_i-p_i^2 & q_i-3p_i^2\\
q_i-3p_i^2 & p_i-9p_i^2
\end{pmatrix}.
$$

Indeed $L_i=(2B+2C-I-3J)f_i$ and $Bf_i\perp Cf_i$.
Use $A$ in place of $B$ at $j$.
Define

$$
\begin{aligned}
r&=p_i p_j,\quad y=\operatorname{Re}(f_j^*f_i),\quad
w=\operatorname{Re}(f_j^*C f_i)-r,\\
u&=\operatorname{Re}(f_j^*AB f_i)-r,\quad
v=\operatorname{Re}(f_j^*AC f_i)-r,\quad
z=\operatorname{Re}(f_j^*CB f_i)-r .
\end{aligned}
$$

The block with rows $K_i,L_i$ and columns $K_j,L_j$ is

$$
\begin{pmatrix}
w & w+2v\\
w+2z & 3r-3y+4(u+v+z)
\end{pmatrix}.
$$

For the lower right entry expand
$(2A+2C-I)(2B+2C-I)=4(AB+AC+CB)-2A-2B+I$.
The product against $f_j,f_i$ gives the contribution $-3y$ from
the last three terms. Removing both state components subtracts $9r$.

On edges use the [incidence](JOINT_INCIDENCE.md) state row
$(Y,R,U,V,Z)$, omitting the common scale.
Here $Y=y,\ R=r,\ U=y-\operatorname{Re}(f_j^*ABf_i)$,
$V=-\operatorname{Re}(f_j^*ACf_i)$ and
$Z=\operatorname{Re}(f_j^*CBf_i)$. Triangle freedom gives
$f_j^*Cf_i=0$. Thus the three needed products are
$(Y-U-R,-V-R,Z-R)$.

On nonedges sum the Gram over pairs of fixed ordered degree classes
$d,h$. The [quotient](JOINT_QUOTIENT.md) gives the sum of $(u,v,z)$
over **all** such pairs by bilinearity. Subtract the edge contributions.
The quotient takes a sum over two marks, so multiply ordinary pair
averages by $ab$, including the edge correction. The three mixed products
need no split by common-neighbor count.

## Verification

Call `review_joint_centered.apply(s)` after the incidence, covariance
and full quotient families. The default uses the six and four columns.
Pass `compact=True` to use only the two defect columns throughout.
Either way `cap=True` adds the extra same-context trace cap.
The implementation takes one orientation per pair up to swapping
the two marks and the two unused contexts wherever allowed.

Run `python3 -B -S review_joint_centered_control.py` for direct
calculations using the stated vectors without the expansions.
The [complex formal example](review_joint.py) checks 4,160 matrix
entries as identities only. On H33 and its two labelled refinements,
212, 1,604 and 4,180 entries agree respectively, including both
column choices and the cap. Rational Schur complements verify
positivity in the real controls. These tests claim no exclusion.
