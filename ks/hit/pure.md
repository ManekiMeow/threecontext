# Angles between four crossings carrying only two labels each

Suppose there are four crossing vertices, each carrying precisely one
label on each side. Then the contact graph on these four vertices is
not a three-edge star. Moreover the sum of squared inner products over
**ordered** pairs of distinct crossings is strictly greater than
$5/4$. In particular at least one pair has overlap modulus greater
than $1/\sqrt8$.

Use the notation of the [two-edge proof](twoedges.md). The derivation
of inequalities (3) and (4) there holds for arbitrary four crossings
carrying two labels, with no restriction on their contacts. In particular with
$Q=a+b$, $g=\operatorname{tr}(Z^2-Z)$ and $r_A=(e_A-1)/8$ we have
$$
 2a-L\le\sqrt{r_A}(4+a-b).
$$
We now use the general upper bounds
$$
 L\le g+4-Q,\qquad
 L\le\sum_{\lambda>1}\lambda(\lambda-1) .                   \tag{1}
$$
Indeed $0\preceq P(E+F)P\preceq Z$, and
$\operatorname{tr}P(E+F)\le Q$, so the first follows by testing
against $Z$ and the second by testing against $(Z-P)_+$.

For the claim about squared inner products we may assume $Z$ has rank four,
since otherwise Cauchy–Schwarz yields $g\ge16/3-4=4/3$.
Hence $u,v\le5$ and $u+v\le6$ as in the two-edge proof.
We have
$$
 g\ge(3-\sqrt{r_A})a+(1+\sqrt{r_A})b-4(1+\sqrt{r_A}).
$$
If both ranks are two, choose $a\ge b$. Then
$g\ge2Q-4-\sqrt2\ge8/3-\sqrt2>5/4$.
If just one rank is two, take $e_A=2$, so
$$
 g\ge2.64(2-u/9)+1.36(3-v/3)-5.44>5/4
$$
by $v\le5$ and $u+v\le6$. If the smaller rank is three, take
$e_A=3$ to obtain
$g\ge2.5(3-u/3)+1.5(3-v/3)-6\ge4/3$.
If both ranks are at least four then $Q\ge5$ and $g\ge2Q-8\ge2$.
There are at most five unordered contacts, because four contacting
crossings would require four disjoint labels within $A$. This proves
the asserted modulus bound.

For a three-edge star the nonzero Gram spectrum is
$1,1,1+s,1-s$, where $s$ is the Euclidean norm of the three edge
overlaps. Thus $s\le7\sqrt3/13<0.933$ by the
[pair bound](../pair_labels.md). Again we have rank four, and
$L\le s(1+s)<1.81$ and $g=2s^2<1.75$.
If both ranks are two or both three, choose $a\ge b$. The lower
bound on $L$ gives $L\ge Q-4\sqrt{r_A}$, which exceeds $1.81$
since $Q\ge10/3$ or $Q\ge4$, respectively.
If just one rank is two, take $e_A=2$, giving
$$
 L\ge1.64(2-u/9)+0.36(3-v/3)-1.44>1.81
$$
since $u\le5$ and $u+v\le6$. If one rank is three and the other
is at least four, take $e_A=3$. Then
$g\ge2.5(3-u/3)+1.5(4-v/2)-6>1.75$.
The remaining case of two ranks at least four was already shown
to require $g\ge2$.
