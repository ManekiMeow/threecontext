# Four low rows have pairwise disjoint neighbourhoods

**Theorem 3.93ah (integer certificates).** Suppose C and B are
positive ten-event contexts in a three-context realization. If
four rows of C have side degree two toward B, their four pairs
of neighbours are **pairwise disjoint**. This holds over ℝ or ℂ in
any dimension and for any size of A, also in triangle-free
extensions of the actual support.

By the [forest](37-forest.md), [path](43-degree-two-path.md) and
[two-path](57-two-paths.md) theorems, the only case to exclude
is 211. Write its four rows D and seven columns U as follows.

    d: {1,2}    e: {2,3}    g: {4,5}    h: {6,7}

Among the six rows outside D, count the contacts on the path
by type. Use C₀ for the number seeing just column 2, P for those
seeing both 1 and 3, E for those seeing just one end, and Z for
those seeing none. By the [four-row theorem](61-four-antichain.md)
no row sees either entire path edge or either entire isolated pair.
Hence C₀,P,E,Z cover all six rows. All six have side degree at
least three by [Theorem 3.93ad](56-five-low.md).

## 1. Six tests suffice

The first four tests exclude these conditions.

1. P=0.
2. C₀=0 with P≥2.
3. C₀=0 with E≥1.
4. E=0 with C₀≥1 and P≤1.

Thus P≥1. If C₀=0 the second and third tests force E=0 and P=1.
Then the reverse neighbourhoods of the three path columns are
exactly {d,w}, {d,e}, {w,e}, with w the unique row meeting both
ends. These three edges form a cycle, contradicting the forest
theorem in the reverse direction. Thus C₀≥1.

If E≥1 use test 5 below. If E=0, test 4 gives P≥2 and we use test 6.

5. E≥1, C₀≥1 and P≥1.
6. E=0, C₀≥1 and P≥2.

## 2. Occurrence bounds

Use the [four-row proof](61-four-antichain.md), now with only the
twelve canonical masks avoiding every complete pair. The path bits
1,2,4 give codes 2,5,1,0 for C₀,P,E,Z respectively. Omit the
masks of a type when its count is zero. For any required lower
bound b≥k on a count, use the same occurrence test with weights
6·1(type)−k. For an upper bound b≤k, negate these weights.
Indeed the weighted sum of the fixed-label Grams after averaging
over relabellings is (b−k) times the common symmetrized Gram.
Hence each such inequality gives the indicated positive
semidefinite restrictions, also when several apply at once.

## 3. Separating the three remaining columns

Use the following refinement for tests 5 and 6 only. For the marked
row w, split each mask M by the number q of its neighbours among
the three columns outside U. Thus max(0,3−|M|)≤q≤3. The same sums
and projections over the refined masks apply. With [a,b]=9 Re ⟨a,b⟩,
t_i=|f_i|², use the [five-row proof](56-five-low.md) for the row
equation at w, including the case q=3 using P_w=Π_A f_w.
Use ∑_{j∈U} t_j≥6 and t_i≤14/15 on D by the
[sector estimate](35-three-hall.md).

For 0<q<3 write z for the sum on the q unlisted contacts and
z′ for the complementary sum on the other 3−q columns. Give
each sum its mass bounds (number of terms minus one through
number of terms). Append Pz=Π_A z and Tz=Π_C z to the Gram
already containing z. Use self-adjointness, idempotence,
[ψ,Pz]=[ψ,Tz]=|z|², and

    [Tz,f_i]=[z,f_i] for a row i,
    [Tz,f_j]=[Tz,T_j]=[z,T_j] for a column j.

Compute Pz′ and Tz′ by subtraction from ψ using the seven columns
of U and z. For either sum s with a terms, use

    8[Ps,Ts] ≤ (a−1)|s|²,  with equality for a=1.

Indeed summing 2(P_j+T_j)−f_j and applying Cauchy–Schwarz
gives this bound, with zero mixed product for one column.

Finally let L_w denote the ray projector at w. Apply the two
column energy bounds of [the projection proof](57-two-paths.md)
to **all ten** columns. Only q unlisted f_j and 3−q unlisted
P_j can contribute, and each list sums over all columns to ψ
before projection. For either list write V_j for its labels, a
for the number of unlisted possible contributions and b for the
energy bound (1 or 1/4 respectively). Hence

    |L_w(ψ−∑_{j∈U} V_j)|² ≤ a(b−∑_{j∈U}|L_w V_j|²).

When a=0 the left side vanishes. These inequalities use only
the existing Gram after projection at w. All projections precede
taking real parts.

## 4. Integer verification

The [checker](../search/degree30/verify_path_four.py) verifies the
[six certificates](../search/degree30/path_four.json.gz). Each
gives a sum of squares plus weighted scalar inequalities and
equations whose constant plus the weighted absolute coefficient
error is strictly negative. Use ten as before for tests 1–4.
In tests 5 and 6 every variable has modulus at most **two**,
apart from the state entries bounded by nine. Indeed z has squared
norm at most two, all its projections have at most this much,
and the other non-state labels have squared norm at most one.
The entries pairing any label with ψ are the corresponding masses.
These bounds survive the normalized averages over rows and
relabellings. ∎

    python -S search/degree30/verify_path_four.py

Consequently a direction containing a two-edge path has at most
**three** low rows. In the case of four low rows there are eight
private columns and only two unlisted columns. Every one of the
other six rows must see at least one of the eight private columns
and at most one column of each pair.
