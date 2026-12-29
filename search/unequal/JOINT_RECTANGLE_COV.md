# Coupling the probability and overlap moments of a rectangle

Use [joint_rectangle_cov.py](joint_rectangle_cov.py) after `joint.extend`.
Take the triples, degree pairs \(d\) and terminal counts \(m_J\)
of [JOINT_RECTANGLES.md](JOINT_RECTANGLES.md). Write
\(t_i=10\|f_i\|^2\) and \(x_{iz}=10 f_z^* f_i\).
All arguments apply over either field. The new Gram is the real part
of the sum of Hermitian outer products of
\[
  \left( (1_{d=D}\,U)_D,\ (m_J)_J\right),\qquad
  U=(1,t_i,t_z,t_w,x_{iz},x_{iw}).
\]
This couples the unweighted rectangle counts with their probability
and overlap moments. The multiplicity block is as before. In
the mixed block the two overlap entries use the inner products of
\(f_i\) with the cell sums for \(z,w\) in the pair \((i,j)\), taking real parts.
They use the same multiplicities as \(t_z,t_w\), respectively.

## Computing the diagonal degree blocks

Fix \(i\). For \(z\) in the neighbor list in \(B\) let
\(u_z=(t_z,x_{iz})^\top\), and define \(u_w\) likewise for the list
in \(Y\). Set \(L_B=\sum_z u_z\), \(H_B=\sum_z u_z u_z^*\),
and similarly for \(Y\). The state equation and the support imply
\(L_B=(M_B,t_i)^\top\), where \(M_B=\sum_z t_z\).

Put \(e=[B=Y]\), \(k=d_B(i)\), \(l=d_Y(i)\). When summing over
the two distinct endpoints, the constant multiplicity is \(k(l-e)\).
Terms in \(u_z,u_z u_z^*\) give \((l-e)L_B,(l-e)H_B\), with
the analogous factor \(k-e\) for \(w\). Finally
\[
  \sum_{z,w\text{ distinct}} u_z u_w^* = L_B L_Y^* - e H_B.
\]
In particular the second diagonal of \(H_B\) contains \(\sum_z |x_{iz}|^2\),
including the squares of the imaginary parts. This agrees with the
[path](JOINT_SWAPPED.md) and [simplex](JOINT_SIMPLEX_ENERGY.md)
uses of `path_edge`. After taking real parts and summing over \(i\)
of fixed degree these formulas need just the
spectral root moments, the edge moments `wedge_second`, `path_edge`,
and one extra scalar per ordered root degree in the full model,
\[
  \mathbb E_i 1_{d=D}\sum_{z\in N_B(i)} t_z\operatorname{Re} x_{iz}.
\]
This coordinate has magnitude at most
\(\sqrt{t_i\sum_z t_z^3}\le\sqrt{(10/9)^3\,10}<4\) pointwise
before averaging, by orthogonality in \(B\).

With \(Y=B\), exchanging endpoints splits the Gram into its symmetric
and antisymmetric parts. We retain both. The calls `apply(s, "mass")`
and `apply(s, "overlap")` use the principal systems omitting the two
overlap or endpoint probability entries, respectively. Neither needs
new coordinates. `apply(s, "joint")` retains all six entries.
`same_only=True` selects \(Y=B\) alone.

Run `python3 -B -S control_rectangle_cov.py` for direct, entrywise
integer comparisons against three known solutions and exact PSD checks.
