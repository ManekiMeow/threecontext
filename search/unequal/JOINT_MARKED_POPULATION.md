# Population moments with both neighbor masses

The [conditional population Gram](JOINT_INVENTORY_COV.md) admits two
more columns with no additional coordinates. For the same fixed root
class \(H\) and the same count vector \(v\), take
\[
  \sum_{i\in H} (M_B(i),M_C(i),t_i,v)(M_B(i),M_C(i),t_i,v)^\top,
  \qquad M_X(i)=\sum_{j\in N_X(i)} t_j.
\]
Here \(B,C\) are the other two contexts in physical label order.
The model uses twice the average over the two orders of the tens.

The products among the first three columns are the root moments
`mass2`, `mass_mix`, `y`, and `second`. To multiply a list mass
by the count of class \(K\), mark \(i,j\) with \(i\in H\) and
\(j\in K\). The pair Gram gives \(M_X(i)\) even if \(j\) belongs
to the list. When \(K=H\) include the missing diagonal \(j=i\).
This is the [mass_count operation](joint_neighbor_frame.py).

Use [joint_marked_population.apply(s)](joint_marked_population.py)
after the inventory lift. Its order-ten blocks contain the order-eight
blocks of `joint_inventory_cov` as principal submatrices. An absent
root class contributes no block. All hypotheses of the inventory lift
still apply. Run `python3 -B -S control_marked_population.py` for direct
integer comparisons using synthetic observations on all 213 original
populations. This checks the algebra without assuming that any such
population admits a realization.
