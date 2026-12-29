# Removing the common endpoint before centering

Use [joint_terminal_projection.py](joint_terminal_projection.py)
after `joint.extend`. Fix an endpoint context \(B\) of size \(b\)
and group the events of \(A,C\) into classes \(H\) according to
source context, optionally refined by one or both degrees. For
\(i\in H\), let \(Y\) be the context other than \(B\) and the
source. Use \(S_X(i)=\sum_{j\sim i,\,j\in X} f_j\),
\(P_X\) for orthogonal projection onto a list, and
\[
  \Phi_i=(\psi,f_i,S_B(i),S_Y(i),P_B f_i).
\]
For each \(z\in B\) concatenate over classes the lists of five vectors
\[
  V_H(z)=\sum_{i\in H,\ i\sim z}(I-P_{\{z\}})\Phi_i.
\]
Writing the resulting list as \(V(z)\), the real Gram
\[
  b\sum_z\operatorname{Gram}V(z)
       -\operatorname{Gram}\left(\sum_z V(z)\right)
\]
is positive semidefinite by summing squared differences. The model
takes ten times this matrix averaged over the compatible orders of
physical context labels. The assertion holds in any real or complex
dimension.

All products are available. For two terminal events \(i,j\), let
\(L=N_B(i)\cap N_B(j)\). In the first sum, their contribution before
multiplication by \(b\) is the matrix of products of
\(\Phi_i,\Phi_j\) multiplied by \(|L|\), less the matrix of products
of their projections on \(L\). Those projected lists are
\[
  (F_L,P_L f_i,F_L,0,P_L f_i),\qquad F_L=\sum_{z\in L} f_z
\]
and the same for \(j\). The fourth column vanishes by triangle
freedom. In the second term the contribution of \(i\) to the summed
list is exactly
\[
  d_B(i)\Phi_i-(S_B(i),P_B f_i,S_B(i),0,P_B f_i).
\]
These formulas use only the ordinary pair cells and their projections.
On the diagonal \(i=j\), take \(L=N_B(i)\). The five-column Gram
uses the root probability, two list masses and
\(\|P_B f_i\|^2\). In particular the two list sums are orthogonal,
and \(P_B f_i\) has inner product \(p_i\) with \(S_B(i)\).

Call `apply(s)` for the two source classes, giving one block of
order ten per distinct endpoint size. The modes `"degree"` and
`"full"` refine classes by the degree towards \(B\) and by both
degrees respectively. None adds variables.
`python3 -B -S control_terminal_projection.py` compares all entries
with direct vector sums on three known solutions and checks each
matrix with integer arithmetic.
