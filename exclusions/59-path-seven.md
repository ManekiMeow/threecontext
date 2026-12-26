# Reverse neighbourhoods opposite a (7,2) event

**Theorem 3.93af (integer certificates).** In a maximal triangle-free
extension of a (10,10,10) support, suppose x in C sees seven
events of A and two events b,d of B. Their C-neighbourhoods satisfy

    2 ≤ |N_C(b)|, |N_C(d)| ≤ 5,
    1 ≤ |N_C(b) ∩ N_C(d)| ≤ 3,
    4 ≤ |N_C(b) ∪ N_C(d)| ≤ 7.

In particular **at least three other C-rows miss both b and d**.
These bounds hold over ℝ or ℂ in any dimension. The upper bounds
also hold in any triangle-free extension with these degrees at x,
since further completion cannot change x by
[Theorem 3.93m](34-strict-total.md). We use maximality for the lower
bounds. The result leaves fifteen profiles of neighbourhood sizes,
without deciding existence for any of them.

## 1. Four groups apart from x

Use [Theorem 3.93ab](53-nested-seven.md). Put H=N_A(x),
R=B∖{b,d}, and label the three unused A-columns u,v,w so that
b sees u,v and d sees v,w. For any C-row, missing b is equivalent
to seeing u or v, by triangle freedom and maximality. Likewise
missing d is equivalent to seeing v or w. Thus C∖{x} splits as follows.

| Group | Contacts in {b,d} | Contacts in {u,v,w} | Size |
|---|---|---|---:|
| P | b,d | none | k |
| L | b | w only | m |
| J | d | u only | h |
| Q | none | v or both u and w, possibly all three | 9−k−m−h |

There are witnesses for the missing b–w and d–u contacts by
Theorem 3.93ab, giving m,h≥1. Reverse the path so m≤h.
Column v must have a neighbour in C, so k+m+h≤8.
Also 1+k+h≤7 by the total degree bound at d. With k≥0 these
are **43 triples**. The sizes in the theorem are respectively
1+k+m, 1+k+h, 1+k, 1+k+m+h. The fifteen triples left are

| k | m | h |
|---:|---:|---|
| 0 | 1 | 2,3,4 |
| 0 | 2 | 2,3,4 |
| 0 | 3 | 3 |
| 1 | 1 | 1,2,3 |
| 1 | 2 | 2,3 |
| 2 | 1 | 1,2 |
| 2 | 2 | 2 |

## 2. Two tests shared with the nested case

The calculation reuses the [nested-case proof](53-nested-seven.md)
with the following changes. The scaling is again [a,b]=9 Re ⟨a,b⟩,
with all projections taken before real parts. Use its §2 on the
six labels x,b,d,u,v,w and one additional event at a time.
The fixed edges are now x–b,x–d,b–u,b–v,d–v,d–w. There is no
averaging over permutations. Use the table above in C and the
unique pattern seeing x in H. In R discard patterns containing
u,v or v,w by [Theorem 3.93ac](55-path-exception.md). Sum the
fixed-label entries over each group P,L,J,Q separately, with
zero on the right when the group is empty.

This test alone excludes twenty triples. Apply also §§3–5 of the
nested-case proof to the following seven and the split case below.

    (0,3,4), (0,3,5), (1,1,4), (1,2,4), (2,1,3), (2,2,3), (3,1,1).

Use five row groups x,P,L,J,Q, omitting empty ones from the pair
calculations. The column groups are b,d,R on one side and H,u,v,w
on the other. The table in §1 determines their incidences, except
for the individual contacts to R,H and those from Q into u,v,w.
Each Q row sees at least one of u,v and at least one of v,w.
The b,d columns are orthogonal to H. Keep the two flags for a
common neighbour in R and H and use all the same projection,
matching and covariance formulas with these groups. In particular
the extra labels at a column in §5 have offset five instead of four.
For the pair Gram it suffices to keep the principal submatrix
omitting the sum on each of the two cells in d,R seen by neither
row of the pair. Keep the sum equations in full.

## 3. The last triple to exclude

At (1,3,3) split by whether **some Q row sees an end u or w**.
The count of these rows among the extra-event patterns is either
at least one or zero. In both tests, a member of R missing Q must
meet both L and J. Indeed by Theorem 3.93ac it has a common
C-neighbour with a member of each of the pairs {u,v},{v,w}.
Outside Q only J can supply the first witness and L the second.

If the count is zero, all Q rows see v only among u,v,w.
The C-neighbourhoods of u,v,w are exactly J,Q,L respectively.
Hence for a member of R its three contacts are determined by
which of the three corresponding row counts are zero, again by
maximality. Match the count and total mass at each resulting
pattern in the column table with the extra-event test. This uses
no assumptions on the unknown incidences with H.

## 4. Verification

The [checker](../search/degree30/verify_path_seven.py) reads
[29 integer certificates](../search/degree30/path_seven.json.gz).
Each verifies a nonnegative linear combination of inequalities
and positive semidefinite forms, plus arbitrary equality
multipliers, whose constant plus the coefficient error bound
is strictly negative. The variable bounds in §6 of the nested
proof apply unchanged. In each coupled test here the largest
nontrivial row group has size at most five, and the largest
column group has size eight. Thus all 28 exclusions are exact. ∎

    python -S search/degree30/verify_path_seven.py
    python -S search/degree30/audit_path_seven.py

The second command independently evaluates the equalities in all
nine coupled tests on indefinite Hermitian examples with complex
entries and prescribed row sums. It checks the identities numerically.
The integer contradiction above is independent of this diagnostic.
Discovery used a numerical dual followed in some cases by least
squares corrections of the equality multipliers, square roots of
nonnegative multipliers and Gram factors before integer rounding.
