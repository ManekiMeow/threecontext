# A singleton feeding a (4,2) column forces two disjoint triples

**Proposition 3.116k (integer certificates).** In a (10,10,10)
realization let x in C see only b in B. Suppose b sees four
events of C and two of A. Write

    S = N_C(b) ∖ {x},     R = C ∖ ({x} ∪ S),     J = N_A(b) = {a,c},
    H = A ∖ J,            D = B ∖ {b}.

Then the C-neighbourhoods of a and c form a **partition of R
into two triples**. All six contacts are actual. Each row of
R has an actual common neighbour in D with the member of J
it misses. This holds over ℝ or ℂ in all dimensions, including
in any triangle-free extension satisfying the hypotheses.

## The two-column counts

Join x to all eight members of H. No triangle arises since x
sees only b in B. Every row of R meets J, since otherwise
it could be joined to b in violation of
[Theorem 3.116f](51-reverse-limit.md). The same argument
works on the actual support enlarged only by the specified
edges at b. In particular every row of R has at least one
actual contact in J.

Let p rows of R see only a in J, q see only c, and 6−p−q
see both. The two C-neighbourhoods are nonempty and distinct
by [Proposition 3.14](04-support-structure.md). After a swap
we have

    0 ≤ p ≤ q,     1 ≤ q ≤ 5,     p+q ≤ 6.

The certificates exclude all 13 cases besides (3,3). Thus each
row's unique J-contact is actual. If the missing contact at
that row had no actual common neighbour in D, we could add it
to the actual support together with the specified edges at b.
This preserves triangle freedom since the row misses b. It
would contradict the partition just obtained.

## Pair and column constraints

Apply the [reverse-degree proof](51-reverse-limit.md), §§2–6,
with |S|=3 and |R|=6. Use the general side degree bounds as
in [Proposition 3.116h](54-four-four.md). The nine rows obey
the lower bounds of two in A and three in B, with upper
bounds of eight per side and nine in total.

For (0,1), (0,2), (0,4), (0,5), (1,1) and (1,5), retain
the unsplit groups S,R. Among the two J-columns the counts
of neighbours in R are 6−p and 6−q. Among ordered pairs of
distinct rows in R exactly 2pq have no common contact in J.
Impose both facts in the unsplit model. For the other cases
split R into its nonempty J-neighbourhood classes as in the
reverse-degree proof.

Only (2,3) needs more than one stage. As in Proposition 3.116h,
each new restriction is proved by assuming that at least one
column violates it. For D-columns the tests impose these
restrictions in order.

1. Every column in D sees at least three rows of C.
2. Every column in D sees some row of R.
3. Every column in D sees at most four rows of C.

The fourth test applies all three restrictions and reaches a
contradiction. These restrictions are local to the (2,3) case.

## Verification

Run the [checker](../search/degree30/verify_four_two.py)
with the [integer data](../search/degree30/four_two.json.gz).

    python -S search/degree30/verify_four_two.py

The upper bound from §6 of the reverse-degree proof is strictly
negative for every stage. ∎
