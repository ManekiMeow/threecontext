# Incidence sums and the frame on the same vectors

Take full context projections A,B,C and put Ψ=ψψ†,
S=2(A+B+C)−3I−3Ψ. As in notes 112 and 116 use unit event vectors g_i,
positive s_i=√p_i, f_i=s_i g_i and δ_i=1−9p_i=‖Sg_i‖². The support may
be any triangle-free extension. These identities hold over ℝ or ℂ in
every dimension. Inner products of vectors below mean their real parts.
In formulas with sums, ⟪ · ⟫ denotes the sum over i∈A averaged over the
six orderings of the contexts. Optionally insert an indicator of the
ordered degree d of i, written ⟪ · ⟫_d. Double sums use this convention with
an additional sum over the second index.

## The cross-context entries

For i∈A put

    u=B g_i,   v=C g_i,   U=(I−A)u,   V=(I−A)v,   z=C u,   w=B v.

In the following line replace each vector by its coefficient on g_y,
y∈B, use Y=⟨g_y,g_i⟩ in the complex convention, and r=s_i s_y. Then

    (S²)_yi = Y + 4w − 9r − 4(U+V−z).                             (1)

Indeed (S²)_yi+9r is four times the matrix coefficient of
(A+C−I/2)(B+C−I/2), using the fact that the two events lie in A and B.
Since w is zero on edges and Y on nonedges, (1) is a linear combination
of the columns of G or N in note 112. Its squared modulus is at most
δ_i δ_y by Cauchy. Sum by ordered endpoint degrees on edges and by root
degree on nonedges. The latter uses ∑_{y∈B}δ_y=1. In the equal-size code
the right side on each edge profile is

    100 [1] − 90([t_i]+[t_y]) + 81[t_i t_y],   t_i=10p_i,

where the ordinary brackets include sampling the two labelled events
uniformly and the profile indicator. Both factors are needed.

Write n=n_B(i)=∑_{y∈B,y~i} f_y and m=n_C(i) similarly. The vectors n,m
are orthogonal by triangle freedom. The existing second-projection and
edge matrices must agree for each d on

    G_d[1,4] = ⟪⟨n,C B f_i⟩⟫_d = ⟪∑_{y~i, y∈B} r Re z_y⟫_d.            (2)

The indices start from zero.

## Three scalar tests and one extra column

Use the quantities

    D₀ = ⟪‖n‖²⟫,       B₀ = ⟪‖A n‖²⟫,      C₀ = ⟪‖C n‖²⟫,
    a = ⟪⟨A n,A m⟩⟫,    e = ⟪⟨C n,B m⟩⟫,
    u₀ = ⟪s_i⟨n,U⟩⟫,    v₀ = ⟪s_i⟨n,V⟩⟫.

D₀ is the sum of neighbour masses. To obtain B₀ expand its square as
the sum over ordered y,t∈B with multiplicity |N_A(y)∩N_A(t)| of
s_y s_t Re⟨g_y,A g_t⟩, including the diagonal. The same expansion gives
C₀ with C in place of A. The variable e is already in the second-projection
Gram, while u₀,v₀ come from the edge columns G[1,2],G[1,3]. For a, expand
over y∈B,t∈C with the same multiplicity and permute the contexts.

For either sign put

    D± = D₀−B₀∓a = ⟪‖(I−A)(n±m)‖²⟫/2,       W± = ⟪‖U±V‖²⟫/2.

Then D± ≥ 0 and

    D± W± ≥ 9(u₀±v₀)².                                              (3)

Indeed apply Cauchy to (I−A)(n±m) and s_i(U±V), and use p_i≤1/9.
Another test with P₂=⟪p_i²⟫ and t=⟪p_i ‖B g_i‖²⟫ is

    [ 2D+         0             4(u₀+v₀)      ]
    [ 0           1−P₂          4t−1−3P₂      ]  ≽ 0.                 (4)
    [ 4(u₀+v₀)    4t−1−3P₂      1−9P₂         ]

This is the Gram of (I−A)(n+m), f_i−p_i ψ and S f_i. In particular
the sign in the cross term comes from S f_i=−f_i+2s_i(u+v)−3p_i ψ.

On nonedges iy, y∈B, put k=|N_C(i)∩N_C(y)|. Sum over these nonedges.
Append k r to the columns w,r,U,V+z of N. The additional column is

    (a, b, −e, a, c),  b=⟪∑ k r²⟫,  c=⟪∑ k² r²⟫.                 (5)

To check this, choose the common neighbour first. After permuting contexts
the sums with w,U,V,z are respectively

    a,    −e,    a−α,    α,     α=⟪⟨A n,B m⟩⟫.

For U use its nonedge coefficient −⟨g_y,A B g_i⟩. For V expand
(I−A)C and for z exchange the endpoints. Every pair reached by first
choosing the common neighbour is a nonedge, so this reordering loses
nothing.

## Simultaneous projection test

The stronger variant applies all three context projections to the same
incidence vectors. Retain the Gram T of

    (W₀,…,W₈)=(f_i,n,m,B f_i,C f_i,C n,B m,C B f_i,B C f_i)

for each ordered degree. This is the leading part of twice.py.
The Gram P after applying Ψ uses the masses p_i, ‖n‖², ‖m‖² and
their products from adjacent_mass.py. Introduce A₀ for the Gram after
applying A. Then P≼A₀≼T. Keep also the Gram of the projected W vectors
with the same grouped partner sums in A as in twice.py. Since these sums
belong to A their cross entries are unchanged. The f_i column is unchanged
as well. The entries A₀[1,3] and A₀[1,4] equal T[1,3]−G_d[1,2] and
T[1,4]−G_d[1,3], with the exchanged identities for row 2. Across all
degrees sum A₀[1,1], A₀[1,2] and T[1,5] to B₀,a,C₀. Reversing the
marked edge in the expansion of n or m gives two more aggregate identities

    ∑_d (A₀[3,5]−A₀[1,8]) = ∑_d (A₀[3,6]−T[6,7]) = 0.

For example expand ⟨A B f_i,C n⟩ over y∈N_B(i) and swap i,y to
obtain ⟨A n,B C f_i⟩ after relabelling. The second identity reverses
i and a C-neighbour.

Let R be the Gram of S W_j for 1≤j≤4. Since S W_j =
2A W_j+2W_{j+4}−W_j−3Ψ W_j, it is exactly

    R_ij = T_ij +4T_{i+4,j+4}−2(T_{i,j+4}+T_{i+4,j})
                    +4((A₀)_{i+4,j}+(A₀)_{i,j+4})−9P_ij.

Summing R₁₁ gives ⟪‖S n‖²⟫. Expand as for B₀, replacing A by S².
The diagonal now contributes ∑ d_B(i) p_i δ_i, and the off-diagonal
uses the same-context columns in curvature.py. Summing R₁₂ gives
4e+8α−9b. This recovers α in (5), allowing V and z to remain separate.

In B, B S² B has trace 1 and kills ψ. Thus R≼T−P on indices 1,3.
On the occupied neighbourhood the compressed trace is
Δ_B=d_B(i)−9‖n‖². Hence R on these indices is bounded above by the
Gram of √Δ_B n, √Δ_B B f_i. For the last diagonal use

    ⟪Δ_B p_i ‖B g_i‖²⟫_d ≤ cap(d) ⟪Δ_B ‖B g_i‖²⟫_d / 10

where cap(d) bounds 10p_i. On the complementary neighbourhood,
S(ψ−n)=−S n gives R₁₁≤⟪(1−Δ_B)(1−‖n‖²)⟫_d. Exchange B,C for
indices 2,4. Finally, among W₀,W₃,W₄,W₇,W₈ each vector is s_i times
the corresponding unweighted word on g_i. After projection onto A−Ψ
or I−A this gives the same cap bound as a matrix inequality, using the
unweighted moments of rootwords.py.

## Implementation and checks

Use `--joint` in the program of [note 118](118-spectral-measures.md).
It keeps those tests and adds the incidence identities above and the
[sign and angle tests](122-signed-entries.md). The first incidence
tests add no variables. The projection test uses 438 variables in the
full degree domain. Each is an entry of a Gram of contractions applied
to vectors of norm at most one, averaged over a uniform root and order.
The program stores P,R scaled by ten relative to the formulas above.

The exact controls in audit_incidence.py check the identities by direct
Gaussian-rational vector arithmetic on H33, its 51-event refinement and
a formal complex 30-event Gram. Only the first two are positive controls.
The different context sizes have different traces |B|−9, so the control
uses the event-level inequalities there. audit_incidence_build.py also
checks the assembled equalities and projected entries on the 30-event
formal control. This does not establish infeasibility of the model.

Run the following from the repository root.

    python -S search/degree30/audit_incidence.py
    python -S search/degree30/audit_incidence_build.py
    python -S search/degree30/audit_pair_charge.py
    python -S search/degree30/audit_signed_paths.py
    python -S search/degree30/audit_signed_angles.py
    python -S search/degree30/run_whole.py --joint
    python -S search/degree30/run_whole.py --joint --dimension19

The all-dimension model has 70,130 variables and 9,657 PSD blocks.
The dimension-19 model has 69,948 variables and 9,651 PSD blocks.
These are moment relaxations of all degree patterns. The sizes are
neither counts of inequivalent graphs nor a certificate of exclusion.
