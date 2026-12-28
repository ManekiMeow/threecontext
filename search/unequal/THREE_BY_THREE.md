# The heavier side of a complete three-by-three block

Suppose a positive $(10,10,11)$ realization over either field in any dimension has a complete $3\times3$ block $X\times Y$ between the tens. Use any triangle-free extension. Choose the order so the probability mass of $X$ is at least that of $Y$. In case of equality the conclusion holds for either order.

**Each of the three rows in $X$ has a private neighbor relative to the other two. Their degrees towards the opposite ten are all between four and six and at least one degree is at least five.** Thus when the mutual degrees of the tens are at most four, even a complete three-by-three block is impossible. When all those degrees lie in $\{3,4\}$ there is nevertheless a [compulsory four-cycle](FOUR_CYCLE.md).

## Proof

The [three-by-four exclusion](THREE_BY_FOUR.md) forces $Y$ to be the entire common list of $X$. Group the other seven columns by their exact subsets of neighbors in $X$, coded by masks from 0 to 6. The three rows have distinct lists since a merger would give a nine alongside a ten. All 312 possibilities up to permutations of the three rows and seven columns are obtained by taking a multiset of seven masks, requiring that each pair of bits differ on some mask, and choosing the lexicographically largest count vector under permutations of the bits. Append the count 3 for mask 7.

Use the [projected Gram system](THREE_BY_FOUR.md#a-projected-gram-argument) on these counts. On its own it excludes 253 patterns by positive definite integer combinations. Then use
$$
\left(\psi,\sum_{x\in X} f_x-\sum_{y\in Y} f_y\right)\ge0
$$
where the last sum is the vector of the final group. The same test with this extra inequality excludes 46 more. The 13 remaining count vectors in mask order are

```
32101003  31111003  23101003  22201003  22111003
22101013  21111103  13201003  12211003  12202003
12201103  03202003  02212003
```

All have positive entries for masks 1, 2 and 4. Summing counts over masks containing each bit gives the asserted degree bounds. These are necessary patterns only. The argument uses the size eleven only to invoke the three-by-four exclusion.

Run `python3 -B -S three_by_three.py` for the [integer checks](three_by_three.py) using the [certificates](three_by_three.json.gz). Optional regeneration uses `--generate`.
