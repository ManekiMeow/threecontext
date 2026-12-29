# Coupling the twelve degree-class populations

Assume a maximal extension at \((10,10,11)\) with all degrees in
\(\{3,4\}\). The prerequisites are [the eight integer tests](JOINT.md),
in particular the **sum16** conclusion. Use the same class order as
[joint_population.py](joint_population.py), namely \(33,34,43,44\)
within each of \(A,B,C\), in order of increasing physical target label.

Write
\[
 u=|E(A,B)|-30,\quad v=|E(A,C)|-33,\quad w=|E(B,C)|-33.
\]
Let \(g,j,h\) count the double fours in \(A,B,C\), respectively.
The certificates give \(2\le u\le4\), \(g+j\le3\), \(h\le1\)
and \(q=2u+v+w+6\le15\). Also \(v,w\ge0\), as the eleven sends
at least \(33\) edges each way. Thus \(q\ge10\) and \(v,w\le5\).
Counting from both ends of each pair now fixes the class sizes,
\[
\begin{aligned}
N_A&=(7-u-v+g,3+v-g,u-g,g),\\
N_B&=(7-u-w+j,3+w-j,u-j,j),\\
N_C&=(11-v-w+h,w-h,v-h,h).
\end{aligned}
\]
Keeping nonnegative entries gives **213** possibilities up to
interchanging \(A,B\). This is a count of aggregate populations.
Some may admit no incidence pattern.

## Linear test

Let \(N\) concatenate the three lists, \(X=(1,N)\), and let \(R\)
interchange \(A,B\) **and** exchange classes \(34,43\) in \(C\).
The physical averaging has two orders, with equal weights. Require
the count part of the population Gram to equal
\[
 \tfrac12\sum_N \lambda_N (XX^\top+(RX)(RX)^\top),\qquad
 \lambda_N\ge0 .
\]
Here \(R\) fixes the constant entry. The top left entry gives
\(\sum_N\lambda_N=1\). For either field put all weight on the realized
population. Thus these rows are necessary even though the relaxation
allows convex mixtures. No symmetry of the graph is assumed.

Optionally let \(T_N\) be the class sums of \(t_i=10p_i\) on this
population, multiplied by its weight. Match the count-by-mass block
to the analogous half-sum of \(XT_N^\top+(RX)(RT_N)^\top\).
A class with count \(k\) contributes between zero and
\(10k\lambda_N/9\), and in a ten it contributes at least
\(k\lambda_N/4\) by the [minor bound](TT_HIGH_MINOR.md).
Class masses in each context total \(10\lambda_N\). Omit zero
classes and eliminate the largest class by that total. Every new
coordinate lies between zero and ten. This optional step leaves the
mass-by-mass entries to the existing Gram constraints.

## Usage

After the joint model, call [joint_inventory.apply(s)](joint_inventory.py)
for the count block alone, or add `marked=True` to match count-by-mass
entries as well. The defaults add 213 or 1555 variables, respectively.
The optional `u` fixes the excess edge count between the tens. The
inclusive bounds `qmin` and `qmax` default to 10 and 15. Any stronger
bounds must be proved separately or imposed as case hypotheses.

Run `python3 -B -S control_inventory.py`. It builds the same list
independently by starting with the class counts in the tens, checks
every pin and interval, and tests both linear systems at all 213
populations with asymmetrically perturbed rational masses. These
are algebraic checks, without a claim of realizability.
