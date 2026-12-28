# Which contexts can have degree five?

See the [plan](PLAN31.md) and the [prior 3–4 result](JOINT_SHORT.md). Consider a maximal triangle-free extension at $(10,10,11)$ with all six directed degrees between three and five at every applicable vertex. Thus every event has two degrees in this range. Use [joint_five.py](joint_five.py). The case label lists **exactly** the families present. The label `34` means that no five occurs.

* $X$ counts events in the eleven with a five towards at least one ten.
* $Y$ counts events in the two tens with a five towards the eleven.
* $Z$ counts events in the two tens with a five towards the opposite ten.

Each count is invariant under exchange of the tens. A double five in a ten contributes once to $Y$ and once to $Z$. In the eleven a hypothetical double five would contribute once to $X$, though strict expansion already rules it out. Pair profiles are filtered on both endpoints, followed by the usual requirement of partners in each view. If $Z$ is absent and another family occurs, we also impose the two basic [common-neighbor tests](JOINT_SQUARES.md), which only need the degree cap between the tens. No conclusion of the 3–4 proof enters this model.

## Products before averaging

Use the full [population table](joint_population.py), with labels $i$ specifying a context and the two degrees in increasing order of **target context index**. For a graph, let $n_i$ be the class size and $t_i=10\sum_{a\in i}p_a$. The table gives averaged products between marks $1,n_i,t_i$ in the same graph. Each family count $N$ is a sum of the appropriate $n_i$. For every named family the following quantities are pointwise nonnegative.

* $(N-1)u$ for $u=1,n_i,t_i,10n_i-9t_i$. The last mark is $10\sum_{a\in i}(1-9p_a)$, nonnegative by the individual probability bound.
* $(N-k)(N-k-1)$ for integers $1\le k<11$ for $X$, or $1\le k<20$ otherwise. Integrality suffices.
* $(N-1)(N'-1)$ for distinct active families, even when they share an event.

Fixing $N=m$ replaces the first group by equalities $(N-m)u=0$. Fixing the number $E$ of contacts between the tens adds $(\sum_{i\text{ in first ten}}d_{i,0}n_i-E)u=0$ for $u=1,n_i,t_i$. The sum equals the contact count on either side. None of these products multiplies two separately averaged values.

Run `python -B -S control_five.py` for direct rational population checks of all seven directions, including swapped tens and deliberately inconsistent fixed totals. These synthetic populations test the formulas only.
