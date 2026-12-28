# Conditioning both sides of a two-step path

[joint_residual.py](joint_residual.py) adds Gram and Cauchy conditions
to the [swapped projection moments](JOINT_SWAPPED.md). These hold for
all context sizes in a positive three-context GHZ realization, with
real or complex vectors, arbitrary probabilities and arbitrary dimension.
They require only a triangle-free extension.

## Orthogonal remainders

Use the usual state-weighted vectors $f_i=\sqrt{p_i}g_i$ summing to
$\psi$, and the real parts of Hermitian products. Fix $x\in A$ with
$S=N_B(x)$, $T=N_C(x)$ and write $F_U=\sum_{j\in U}f_j$.
Take $Z=S$ and separately $Z=B\setminus S$. For each $b\in B$ let
$$
Q_b=I-\sum_{y\in N_A(b)\cup N_C(b)}g_yg_y^*.
$$
This is an orthogonal projection by triangle freedom. With
$\Phi=(\psi,F_S,F_T,f_x)$ take the Gram
$$
R_Z(x)=\sum_{b\in Z}\operatorname{Gram}(Q_b f_b,Q_b\Phi).
$$
For $Z=S$ the final column vanishes. The row class $d$ is the
ordered degree of $x$ with entries clipped to $[3,4]$, precisely
as in the swapped moments. The model uses ten times the average
over physical context orders of the given sizes and over uniform
$x\in A$, with the indicator of class $d$ inside this average.

For each $y\in A\cup C$ put
$$
h_y=|N_B(y)\cap Z|,\quad u_y=g_y^*F_Z,\quad v_y=g_y^*\Phi,
\qquad E_D=\sum_{b\in Z}\|P_D f_b\|^2\quad(D=A,C).
$$
Here $P_D$ is the full context projection. Direct expansion gives
$$
\begin{aligned}
R_{00}&=\|F_Z\|^2-E_A-E_C,\\
R_{0,*}&=(F_Z,\Phi)-\sum_y\operatorname{Re}(\overline{u_y}v_y),\\
R_{*,*}&=|Z|\operatorname{Gram}(\Phi)
  -\sum_y h_y\operatorname{Re}(v_y^* v_y).
\end{aligned}
$$
In the last line $v_y$ is a row vector. Since $u_y$ uses either
the second entry of $v_y$ or the first minus the second, the
two sums need only its Gram.

* For $y\in A-\{x\}$, the first three columns are the two
  [swapped moments](JOINT_SWAPPED.md#swapping-the-centre) and
  their mass column, including the mixed moment. The last entry
  is zero. At $y=x$ all four entries equal $\sqrt{p_x}$.
* For $y\in C$ away from $N_C(x)$, the last two entries vanish
  and the second uses the cross-context swapped moment.
  On $N_C(x)$ the second vanishes by triangle freedom and
  $v_y=(\sqrt{p_y},0,\sqrt{p_y},g_y^*f_x)$. The final norm
  comes from the edge energy of $x$ towards $y$.

The respective partner averages have multipliers $|A|-1$ and
$|C|$. The common count into $B$ and degree of $y$ into $B$
are fixed within each of the relevant swapped classes. They give
$h_y$ for both choices of $Z$.

## Traces on the two sides

For either $D$, the exact inequality
$$
E_D\ \ge\ \sum_{y\in D:h_y>0}\frac{|u_y|^2}{h_y}
$$
follows by summing
$\sum_{b\in Z\cap N_B(y)}|g_y^*f_b-u_y/h_y|^2\ge0$.
This separates the two-step energy by root class, intermediate
side and membership in the root neighbourhood.

On $D=C$ the trace is known from the $x,b$ pair Gram by summing
the norm of the $C$ projection of $f_b$. The same Gram gives
its contribution on $N_C(x)$ by restricting that projection
to the common cell. Apply the inequality separately to $N_C(x)$
and its complement. For $D=A$ and $Z=S$ use the exact contribution
at $y=x$ in place of its Cauchy bound. This is the sum of reverse
edge energies $|g_x^*f_b|^2$.

Keep one variable for each averaged $E_A$ using the stated factor
of ten. It is at most ten since every term is bounded by $p_b$.
Its sum across root classes has the exact double count
$$
\sum_{x\in A} E_A(x)
=\sum_{b\in B}n_b\sum_{y\in A}|g_y^*f_b|^2,
\qquad n_b=d_A(b)\text{ or }|A|-d_A(b)
$$
according to $Z$. With the averages above the right side is
$|B|$ times the average of $n_b$ multiplied by the scaled reverse
edge energy, on ordered pairs from $B,A$.

## Use and controls

After `joint_swapped.swapped(s)` or the full joint assembly, call
`joint_residual.apply(s)`. At $(10,10,11)$ in degrees three and
four this uses 24 additional variables and 24 PSD blocks of order
four or five. Alternatively pass `exact=False` to replace $E_A$
by its lower bound and omit the double count, with no new variables.
This weakens the Gram by increasing its first diagonal. The checker
clears the Cauchy denominators with the least common multiple of
$1,\ldots,|B|$.

Run **python3 -B -S control_residual.py**. The [control](control_residual.py)
forms the matrices directly from $Q_b$ on H33, an asymmetric split
and a split with three unequal sizes. It compares all entries before
checking both versions with exact arithmetic, including all additional
equations and inequalities. No exclusion follows solely from these
positive controls.
