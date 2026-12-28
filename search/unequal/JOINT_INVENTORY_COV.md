# Third population moments at a marked root

After the [inventory lift](JOINT_INVENTORY.md), the existing coordinates
give every moment of the twelve class counts \(N\), including third
moments. Use the seven-component vector
\[
  v=(1,N_{A,43},N_{A,44},N_{B,44},N_{C,34},N_{C,43},N_{C,44}).
\]
It determines all twelve populations affinely. In particular
\(u=N_{A,43}+N_{A,44}\), and the last three components determine both
mixed edge totals.

For one degree class \(H\), sum the outer products of \((t_i,v)\)
over its members \(i\). The upper left entry is the sum of \(t_i^2\),
available from the root second moment. The off-diagonal entries are
the products of the class mass \(\sum_{i\in H}t_i\) with \(v\),
available from the population Gram. The lower block is exactly
\(N_H vv^\top\). Average that block using the two orientations of each
population, with weight \(\lambda_N/2\) on each. All entries use the
same average and the code clears the denominator two. This argument
applies to any realization over either field. All inventory
prerequisites remain necessary.

Call [joint_inventory_cov.apply(s)](joint_inventory_cov.py) immediately
after the inventory lift. Both unmarked and marked lifts work.
The extra eight blocks have order eight and introduce no coordinates.
Run `python3 -B -S control_inventory_cov.py` for direct, exact Gram tests
on every allowed population and class.
