# Independent reconstruction from the conditions alone

I wrote this part from the supplied conditions.txt before consulting module source, proof notes or controls. The letter names introduced here are local. Only sums of unnormalized inner products are required. The source may choose a different basis for these sums. I use ten events throughout.

## Moment convention

Choose phases so that <g_i,psi> = sqrt(p_i), or intrinsically take f_i = g_i <g_i,psi>. Then

    psi = sum_{i in A} f_i = sum_B f_i = sum_C f_i
    [f_i,psi] = ||f_i||² = p_i,   [f_i,f_j] = delta_ij p_i in one context
    [f_i,f_j] = 0 on cross nonedges

where [u,v] = Re <u,v>. Work in the realification, preserving complex projections as real self-adjoint idempotents. Every Gram matrix below is positive by taking the sum of squared norms of real linear combinations. The same applies to gramians of complex scalars using conjugation and real part. Distinct ordered choices carry positive weights. Test zero frequency by using totals, avoiding division by a count which may vanish.

A natural normalized functional is E = (1/60) sum_{(A,B,C)} sum_{i in A}, with six orders. For j in A other than i use E sum_j or (1/9) E sum_j. For j in B use E sum_j or (1/10) E sum_j. Every marginal must account for nine or ten partners including zero entries. For an unordered statistic on distinct partners divide the ordered count by two. Group sums by pair type. Cauchy and positivity survive grouping directly in a direct sum over occurrences. Exchanging B,C or i,j is a permutation when it respects the marked contexts.

## Pair vectors, projections and double counts

For anchors i,j, partition each unused context X by incidence bits (a,b) to i,j, respecting graph orientation. Put e_U = sum_{k in U} f_k. Then

    sum_{U in X} e_U = psi,   [e_U,e_V] = p(U intersect V) for U,V in X
    [e_U,e_V] = sum_{k in U,l in V} [f_k,f_l] for distinct contexts
    [f_i,e_{N_X(i)}] = p_i, [f_i,e_{outside N_X(i)}]=0.

Use psi, f_i, f_j and all e_U in one Gram matrix. Entries involve at most four marked events. In particular any class of common neighbors of i,j in B is orthogonal to any class of C meeting either i or j. More generally a common incidence bit 1 kills that cross entry by triangle freeness. Empty and full classes respectively give zero and psi. Class-size times frequency is the count of marked triples. Mass is between max(0,(size-1)/9) and min(1,size/9). For any equal-size representations of one sum, reorder the finite sum over all events with its adjacency indicators before regrouping. For i,j in A and k in B, k meeting i and j, the triple can be read with marked edge i,k and j in N_A(k) minus i. Missing one incidence instead counts j in A outside N_A(k). In four-event sums keep the incidence pattern on all four including the possible fourth edge, then forget the edges unused by either marginal. This gives triple and quadruple transport equations without assuming any transitivity of pair types.

Use P_X = sum_{x in X} g_x g_x*. Augment the Gram matrix with P_X f_i and P_X f_j. Write z_{Xi}=P_X f_i. These satisfy

    [psi,z_{Xi}]=p_i,  [z_{Xi},z_{Xj}] = [f_i,z_{Xj}]
    [z_{Xi},e_U] = [f_i,e_U] for U in X,
    [z_{Xi},e_U] = 0 for U in Y distinct from X contained in N_Y(i) (i in A distinct from X,Y),
    [z_{Xi},z_{Yi}] = 0 for X,Y distinct from each other and i's context.

The two zeroes use N_X(i) perpendicular to N_Y(i). Prefixing the same projection to all vectors makes another positive Gram matrix, and subtracting this Gram matrix from the original corresponds to I-P_X. The complete sums are sum_{j in A} z_{Xj}=psi and sum_{j in S} z_{Xj}=P_X e_S. The same equations hold for w_{XYi}=P_X P_Y f_i after replacing z by w and P_X by P_X P_Y. Reverse the order in the adjoint, e.g. [w_{XYi},e_S]=[z_{Yi},P_X e_S], [w_{XYi},w_{XZj}]=[z_{Yi},P_X P_Z f_j]. For sum over partners with common first anchor i and any fixed vector v_i, the entry summed over j in S is [v_i,P_X P_Y e_S]. For S the neighbors of i in a third context U, P_Y e_S is supported outside N_Y(i) whenever Y,U differ and i lies in neither. Gram matrices can therefore include all the sums, their projections, and their projections twice. Additionally z_{Xi} decomposes into orthogonal summands indexed by classes in X. Their norms squared are sums of |<g_k,f_i>|². Restricted projections are substituted by restricting that sum. This is the source of common-neighbor entries even for nonadjacent pairs.

For any weights t_i depending on the root, common neighbors obey

    sum_{i in A} t_i sum_{j in A minus i} |N_B(i) intersect N_B(j)|
    = sum_{k in B} (d_A(k)-1) sum_{i in N_A(k)} t_i.

Replacing the summand by t_i u_j, or retaining the degree of k, gives the finer capacities. Sum over j with at least one common neighbor is at most the right hand side for t_i >= 0. For i in C and j in N_A(i), N_B(j) is contained in B outside N_B(i). Counting the fan with one more vertex k gives

    sum_{j in N_A(i)} sum_{k in N_B(j)} h(i,j,k)
    = sum_{k in B outside N_B(i)} sum_{j in N_A(i) intersect N_A(k)} h(i,j,k).

This holds for h = 1, any of the masses and any projected pair entry, retaining degree labels common to both views. The union over j is exactly B outside N_B(i) by maximality.

## Local mass, defect and variance estimates

For i in A put x=p(N_B(i)), y=p(N_C(i)), z=1-x-y. The three orthogonal vectors b=e_{N_B(i)}, c=e_{N_C(i)}, r=psi-b-c have squared norms x,y,z and inner products with f_i equal to p_i,p_i,-p_i. For real a,b',c' the squared norm

    ||f_i-a b-b' c+c' r||² = p_i-2(a+b'+c') p_i + a² x + b'² y + c'² z

is nonnegative. Minimizing gives 1/p_i >= 1/x+1/y+1/z. Conversely z>0 follows from [r,f_i]=-p_i. The orthogonal projection residual inside N_B(i) is ||P_B f_i-a b||² = ||P_B f_i||²-2a p_i+a² x, and similarly for C. With g_i instead use coefficients scaled by sqrt(p_i), yielding terms ||P_B g_i||²-2a p_i+a² p_i x. A joint Gram matrix starts with g_i, P_B g_i, P_C g_i, sqrt(p_i) b, sqrt(p_i)c, sqrt(p_i)r. Those two projections are mutually orthogonal and are perpendicular to r and the opposite neighbor sum, so g_i-P_B g_i-P_C g_i is perpendicular to both projections. This last vector paired against sqrt(p_i)r has entry -p_i. A weight p_i on any one of these matrices comes from multiplying all its vectors by sqrt(p_i). For any real-valued group variable m_i, Cauchy gives sum m_i² >= (sum m_i)²/count. For mixed p_i and masses x,y,z the Gram matrices of the scalar lists 1,p_i,x,y,z and the weighted scalar lists sqrt(x)(1,p_i) etc. give all linear variance estimates by coefficient substitution. In particular sum_i p_i² x_i equals sum_edges p_i² p_j and z-weighted versions follow by subtraction. Also 1-9p_i >=0, and on edges (1-9p_i)(1-9p_j) = 1-9(p_i+p_j)+81 p_i p_j. Summing over all ordered cross edges the p_i p_j term is sum_i p_i (x_i+y_i), and the sum of the linear terms is 2 sum_i p_i (d_B(i)+d_C(i)). The deficit product totals over all ordered cross pairs, including nonedges, are six, since each context has deficit sum one.

## Projected overlap and trace equations

Use H_X(i,j) = <g_i,P_X g_j>, h(i,j)=<g_i,g_j>. H_X is zero without a common X neighbor for i,j outside X. For the two contexts other than X use Gram matrices of any of the complex scalars h, H_X, sqrt(p_i p_j), with whatever common-neighbor and adjacency conditions index the sum. If i,j in A, H_B and H_C may occur together, including on the diagonal. Summing over j in a complete context,

    sum_j H_X(i,j) sqrt(p_j) = sqrt(p_i),
    sum_j |H_X(i,j)|² = <g_i,P_X P_{context(j)} P_X g_i> <= H_X(i,i).

The difference is ||(I-P_{context(j)})P_X g_i||². Analogous row sums hold for h, and sum_j |h(i,j)|² = H_{context(j)}(i,i). For cross h, summing over ordered contexts gives Q. For traces write

    D = sum_{A != B} tr(P_A P_B P_A P_B),
    C = sum_{A,B,C distinct} tr(P_A P_B P_A P_C).

D is the sum of |H_B(i,j)|² over all i,j in A and ordered A,B. C is the sum of |H_A(i,j)|² over i in B,j in C and all orders, or the sum of Re(H_B(i,j) conjugate(H_C(i,j))) over i,j in A and all orders. These include diagonal contributions. Also tr(P_A P_B P_C)=0 by triangle freeness. Thus by expanding words and rotating under trace,

    tr F = 30,   tr F² = 30+Q,   tr F³ = 30+3Q,   tr F⁴ = 30+6Q+D+2C.

The complement of psi subtracts 3^k from tr F^k, so any nonnegative polynomial on [0,41/20] summed over that complement gives a trace inequality. In particular W = (2F-3I)²-9 psi psi* is positive with tr(F W)=3, tr(F² W)=4D+8C-3Q-51 in [0,123/20]. Its diagonal in any context is 1-9p_i, since the two opposite projections of g_i are orthogonal. Cauchy on W gives the product of two deficits as an upper bound on the squared modulus of its corresponding entry. On cross edges, i in A and j in B, <g_i,Wg_j> = -3 h(i,j) -9 sqrt(p_i p_j) +4 <g_i,(P_B P_A + P_B P_C + P_C P_A)g_j>. Here F² has the three direct words AA, AB, BB while F has two, giving (4*3-12*2+9)h = -3h. The other words AC, CB, CC vanish by triangle freeness. The analogous same-context identity is <g_i,Wg_j> = delta_ij-9 sqrt(p_i p_j)+4 <g_i,(P_B P_C+P_C P_B)g_j>.

The derivations do not establish any stronger spectral or combinatorial input than conditions A/B. They identify families of consequences, not the precise coordinate choices of unseen source.
