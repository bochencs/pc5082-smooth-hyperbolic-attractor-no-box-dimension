# A smooth hyperbolic attractor without box dimension

Solution to OpenPhysics Commons problem PC-5082 (PC-005082).

**Theorem.** There is a \(C^\infty\) diffeomorphism of \(S^{16}\) with an open trapping set \(U\), so \(f(\overline U)\subset U\), for which
\[
 \Lambda=\bigcap_{n\ge0} f^n(\overline U)
\]
is uniformly hyperbolic, has a dense forward orbit, and satisfies
\[
             \underline{\dim}_B\Lambda<3.30<3.45<\overline{\dim}_B\Lambda .
\]
The unstable bundle is one-dimensional.

This gives a negative answer to the attracting case of [Jurga, Question 5.2](https://arxiv.org/pdf/2102.04375). [Banaji, Theorem 1.2 and Corollary 1.3](https://arxiv.org/pdf/2612.11237) constructs self-affine sets with different lower and upper box dimensions, including a strongly separated example that supports an expanding map. We use his two types of digit and his two scales, adapting them to a quadratic unit. This change lets us satisfy the endpoint identities for a smooth trapping construction. [Le, Theorem 1 and Corollary 2](https://hexagonmath.org/pdf/2612.04131v1) also gives self-affine examples using different linear parts.

The challenge here is that a trapping attractor must contain its local unstable manifolds. Piecewise constant fiber translations on a circle covering would give jumps, while interpolating the individual translations could break the fine coincidences used to upper bound the lower box dimension. We use a finite set of labeled tubes with a common arc. Each tube follows an entire word of tubes. The sum of letter weights along a word equals the contracted weight of its initial tube. This identity allows smooth displacements with *exact* prefix translations in corrected coordinates. We bound the covering number of the entire attractor, including the common arc.

## 1. Words and weights

Fix \(Q=2^{128}\). Let \(\lambda>1\) and \(\beta=\lambda^{-1}\) be the roots of \(X^2-QX+1\), so \(Q-1<\lambda<Q\) and \(\beta^2=Q\beta-1\). Put
\[
 A=\operatorname{diag}(\beta,\beta,\beta^2),\quad
 t=\sum_{j\ge1}\beta^{j!},\quad
 m=\lfloor\lambda/4\rfloor,\qquad l=\lfloor\lambda^2/4\rfloor .
\]
Write \(E_1,E_2,E_3\) for the coordinate vectors of \(\mathbb R^3\), and \(D_s=\{0,\ldots,s-1\}\) for a positive integer \(s\).

Use 17 letters labeled \(e=0,\ldots,16\), of weights \(w_e\in\mathbb R^3\). Letter 0 has weight zero. The other weights are
\[
        \pm v,\quad \pm\beta v,\qquad v\in\{E_1,t E_1,E_2,E_3\}.
\]
We construct words \(\sigma_e\) of a common length \(D\ge100\), indexed from 0, such that
\[
 \sigma_e(0)=\sigma_e(D-1)=0,\qquad
 S_{e,i}:=\sum_{j<i} w_{\sigma_e(j)},\qquad S_{e,D}=A w_e.          \tag{1}
\]
Every word will contain every letter. All words start with the same collection of excursions as follows.

1. Begin with the zero letter. For each nonzero letter append that letter followed by the letter of opposite weight.
2. For each \(a,b\in D_m,\ c\in D_l\), append \(a\) letters of weight \(E_1\), then \(b\) letters of weight \(t E_1\), then \(c\) letters of weight \(E_3\), followed by a zero letter. Return to zero total weight by appending the opposite letters in reverse order.
3. For each \(d\in D_m\), append \(d\) letters of weight \(E_2\), then a zero letter, then \(d\) letters of weight \(-E_2\).

In particular the prefixes at occurrences of the zero letter in \(\sigma_0\) include every vector
\[
       (a+tb,0,c),\quad (0,d,0),\qquad a,b,d\in D_m,\ c\in D_l .     \tag{2}
\]

Finish word \(e\) by spelling out \(A w_e\) along its single coordinate axis. For an initial weight \(v\) or \(\beta v\) on the first two axes we need respectively \(\beta v\) or \(\beta^2v\). For the third axis we need \(\beta^2 v\) or \(\beta^3 v\). Use the single letter for \(\beta v\). For the other two use
\[
       \beta^2 v=Q\,\beta v-v,\qquad
       \beta^3 v=(Q^2-1)\beta v-Q v.
\]
Take the positive summands first, then the negative ones, and reverse all signs for negative initial weights. No such addition is needed for letter 0. Pad each word by zero letters to the same length, with at least one final zero. This proves (1).

Let \(\mathcal P(t)\) consist of the prefix translations \(S_{e,i}\), \(0\le i<D\), over all the words. Every translation is of one of the following types:
\[
       (x,0,z)\quad\text{or}\quad (0,y,0).                          \tag{3}
\]
Each first coordinate has the form \(u+t v\), with \(u,v\in\mathbb Z[\beta]\) from fixed finite lists. We will use \(\mathcal P(s)\) for the identical construction with \(t\) replaced by any \(s\in[0,1]\), preserving letter indices. The numbers of possibilities in the respective coordinates are bounded by
\[
                16\lambda^2,\qquad 16\lambda,\qquad 16\lambda^2.    \tag{4}
\]
Indeed the main excursions contribute at most \(m^2,m,l\) values, since they trace the same axis segments on their return. The opposite pairs contribute at most 17 additional values. The finishing paths on the respective axes have total lengths at most \(4Q+8,\,2Q+4,\,2Q^2+4Q\), including both signs. Padding adds no new terminal sum outside those paths and zero. These bounds imply (4).

## 2. The two covering estimates

For a finite family of translations \(\mathcal R\), write
\[
 \mathcal K(\mathcal R)=
 \left\{\sum_{i=0}^\infty A^i r_i : r_i\in\mathcal R\right\}.
\]
Let \(K_-\) use exactly (2) and \(K_+\) use all of \(\mathcal P(t)\). No restrictions on concatenation are imposed in either definition. Write \(N_r\) for the least number of radius-\(r\) balls needed to cover a set. We can use the maximum norm and fixed multiples of the radius in the estimates, since bounded changes of that kind do not affect box dimensions.

We prove
\[
       \overline{\dim}_B K_-\ge \frac52-\frac6{\log_2\lambda},
       \qquad
       \underline{\dim}_B K_+\le \frac94+\frac5{\log_2\lambda}.       \tag{5}
\]
A prime on an element of \(\mathbb Z[\beta]\) denotes conjugation \(\beta\mapsto\lambda\). Any nonzero \(u\) there has
\[
                       |u|\,|u'|\ge1                              \tag{6}
\]
because its norm is a nonzero integer. The two roots are irrational, since \(Q^2-4\) lies strictly between consecutive squares. For \(n=h!\), put
\[
 t_h=\sum_{j=1}^h\beta^{j!},\qquad
 0<t-t_h\le 2\beta^{(h+1)!},\qquad
        \lambda^n\le t_h'\le 2\lambda^n .
\]
Replacing \(t\) by \(t_h\) throughout a fixed coding changes its position by at most \(C\beta^{(h+1)!}\), with \(C\) independent of \(h\). This follows by summing the geometric series and using the finite lists in §1. All constants below may depend on the fixed construction.

**Separated sets.** Use \(n\) digits of the first kind in (2), then \(n\) of the second, then zeros. At parameter \(t_h\) the resulting \(m^{3n}l^n\) choices give points
\[
 \left(P+t_h R,\ \beta^n T,\ Z\right),
\]
where \(P,R,T\) are independent sums of \(n\) successive powers of \(\beta\) starting at order zero with digits in \(D_m\). The sum \(Z\) uses \(\beta^2\) in place of \(\beta\) and digits in \(D_l\).

For a difference \(\Delta P\) between distinct digit lists,
\[
           |\Delta P'|\le (m-1)\frac{\lambda^n-1}{\lambda-1}
                          <\lambda^n/2.
\]
If the largest index with different digits is \(r\), its leading conjugate term dominates the smaller ones, giving
\[
           |\Delta P'|\ge\lambda^r
                 \left(1-\frac{m-1}{\lambda-1}\right)>1/2.
\]
The same bounds hold for differences of \(R,T\). Therefore if the \(R\) lists differ, \(|t_h'\Delta R'|> \lambda^n/2\) dominates \(|\Delta P'|\). If only the \(P\) lists differ their conjugates already separate. Thus every changed pair of lists gives a nonzero first-coordinate difference, whose conjugate is bounded by \(2\lambda^{2n}\). By (6) that coordinate differs by at least \(\beta^{2n}/2\).

For the second coordinate, (6) and the bound on \(\Delta T'\) give separation at least \(\beta^{2n}\) whenever that list changes. For \(Z\) the same dominant-digit proof with \(\lambda^2,l\) gives nonzero differences with conjugate bounded by \(\lambda^{2n}\). Again we have separation at least \(\beta^{2n}\).

The parameter replacement costs \(o(\beta^{2n})\). Hence at \(t\) these points are \(\beta^{2n}/4\)-separated for large \(h\). Since \(m\ge\lambda/8\) and \(l\ge\lambda^2/8\), this proves the first bound in (5).

**Efficient covers.** Take
\[
             k=\lfloor(h+1)!/3\rfloor,\qquad r=\beta^{2k}.
\]
The parameter replacement now costs \(o(r)\) and \(n/k\to0\). Work at \(s=t_h\). For any block of \(k\) digits from \(\mathcal P(s)\), the sum of its first coordinates weighted by \(1,\beta,\ldots,\beta^{k-1}\) lies in \(\mathbb Z[\beta]\). It is uniformly bounded in the real embedding. Its conjugate has absolute value at most \(C\lambda^{k+n}\) by the finite lists and the bound on \(t_h'\). By applying (6) to differences, at most
\[
                              C\lambda^{k+n}                       \tag{7}
\]
such sums occur.

For the first block of \(k\) digits the pair of second and third coordinates has at most \(32\lambda^2\) possibilities per digit by (3)–(4). Thus the number of possible vector sums for this first block is bounded by
\[
                           C\lambda^{k+n}(32\lambda^2)^k .         \tag{8}
\]
Among the next \(k\) digits keep only the first two coordinates, now factoring out \(\beta^k\). For a fixed pattern of the two types with \(j\) digits of the first kind in (3), the first coordinate has at most
\[
 \min\!\left((16\lambda^2)^j,C\lambda^{k+n}\right)
       \le C\,4^j\lambda^{j+(k+n)/2}
\]
possibilities by (4) and (7). The second has at most \((16\lambda)^{k-j}\). Summing over at most \(2^k\) patterns gives at most
\[
                          C\,32^k\lambda^{3k/2+n/2}                \tag{9}
\]
possibilities.

The third-coordinate tail after \(k\) places and the other tails after \(2k\) places are bounded by \(C r\). Combining (8) and (9), then undoing the parameter replacement, yields
\[
              N_{C r}(K_+)\le C\,1024^k \lambda^{9k/2+3n/2}.
\]
Division of logarithms by \(2k\log\lambda\) proves the second bound in (5).

## 3. A smooth trapping embedding

Work first on the eight-dimensional space with coordinates
\[
        x\in\mathbb R/\mathbb Z,\qquad u\in\mathbb R,\qquad
        v\in\mathbb R^3,\qquad z\in\mathbb R^3 .
\]
Write \(\|x\|\) for distance to zero on the circle. Put \(\delta=1/(10D)\) and \(\tau=D^{-100}\). Choose smooth cutoffs with values in \([0,1]\) as follows:
\[
 \begin{array}{lll}
 \chi(x)=0\quad(\|x\|\le\delta),&&\chi(x)=1\quad(\|x\|\ge2\delta),\\
 \xi(x)=0\quad(\|x\|\le2\delta),&&\xi(x)=1\quad(\|x\|\ge3\delta).
 \end{array}
\]
Let
\[
 C_e(x)=e\chi(x),\qquad
 H_e(x)=(\cos(2\pi x),\sin(2\pi x),e\xi(x)).
\]
On the closed interval \([0,1]\) choose a smooth function \(\rho\) equal to zero on \([0,1/4]\) and one on \([3/4,1]\), and put \(P_e(x)=\rho(x) w_e\).

For \(x\in[i/D,(i+1)/D]\) use \(y=Dx-i\in[0,1]\) and \(a=\sigma_e(i)\). Define
\[
 \begin{split}
 B_e(x)&= S_{e,i}+P_a(y)-A P_e(x),\\
 F(x,u,v,z)&=\left(Dx\bmod1,\ \tau u+C_a(y),\
                       \tau v+H_e(x),\ A z+B_e(x)\right).           \tag{10}
 \end{split}
\]
The index \(e\) will be a tube containing the input point. The displacement is smooth at each internal partition point, since \(P_a\) equals its terminal weight near 1 and is zero near 0. The identity \(S_{e,i}+w_{\sigma_e(i)}=S_{e,i+1}\) matches the two formulas with all derivatives. Also \(C_a\) vanishes in a neighborhood of either endpoint of its argument. At the circle seam the first and last letters are 0, and \(S_{e,D-1}=A w_e\). Thus \(B_e\) vanishes on the first and last subintervals. On \(\|x\|<2\delta\), the entire formula is independent of \(e\).

Choose \(R>0\) so large that \(\beta R+\sup_{e,x}|B_e(x)|<R\). Use the open set
\[
 \mathcal U=\bigcup_e
 \{(x,u,v,z): |u-C_e(x)|<1/5,\quad |v|<20,\quad |z|<R\}.
\]
Here vector norms are Euclidean. Use (10) on a neighborhood of \(\overline{\mathcal U}\), enlarging the three radii to \(1/3,21,R+1\). Distinct tubes can overlap only where \(\|x\|<2\delta\). The formulas agree there. Thus \(F\) is smooth on the enlarged set. Each image from the closure of the original tube \(e\) lands strictly in the tube \(a\). Indeed \(|u|<17,\ |H_e|<17\) and \(\tau\) is small. This proves \(F(\overline{\mathcal U})\subset\mathcal U\).

The derivative of \(F\) in these coordinates is block lower triangular with diagonal blocks \(D\) and \(L=\operatorname{diag}(\tau,\tau I_3,A)\). Both are invertible. To check injectivity on the enlarged set, if two distinct angles have the same image their first two entries of \(H\) differ in Euclidean norm by at least \(2\sin(\pi/D)\ge4/D\). This exceeds \(42\tau\), so their images in \(v\) differ. For a fixed angle in the first or last subinterval, \(C_a=0\) since \(a=0\), and the \(u\) output determines \(u\). Thus the input tube is known or all the admissible formulas agree. For a fixed angle outside those subintervals, \(\xi=1\). Distinct input tubes have third entries of \(H\) separated by at least 1, again exceeding \(42\tau\). Within the same formula all three fiber variables are recovered by invertible affine maps. This proves the embedding assertion.

## 4. The invariant set and its coding

Let \(\mathcal A=\bigcap_{n\ge0} F^n(\overline{\mathcal U})\). It is compact and \(F\) is a homeomorphism of \(\mathcal A\) onto itself. There is a coding by the two-sided finite directed graph of paths
\[
             e_j\xrightarrow{\ i_j\ }e_{j+1}=\sigma_{e_j}(i_j),
                 \qquad i_j\in D_D,\quad j\in\mathbb Z.
\]
For each path let
\[
     x_j=\sum_{k\ge0} i_{j+k}D^{-k-1}\in[0,1].
\]
Then \(Dx_j-i_j=x_{j+1}\), with endpoint 1 interpreted as 0 on the circle. The closed subinterval convention in (10) makes the formula valid for either endpoint representation. The affine recurrences in the remaining variables have a unique bounded solution along this path. Indeed sum the displacements in (10) from the infinite past, weighted by powers of \(L\). They converge uniformly. The resulting solution is in the respective tubes. For example \(|u_j|\le16/(1-\tau)\) and \(|u_j-C_{e_j}(x_j)|=\tau |u_{j-1}|<1/5\). The \(v,z\) bounds follow from the same geometric series. The coding is continuous and intertwines the shift with \(F\).

Conversely use the full orbit of any point of \(\mathcal A\), representing its angles in \([0,1)\) with digits \(i_j=\lfloor D x_j\rfloor\). Starting arbitrarily far in the past choose a tube containing that point, and propagate tube indices forward using (10). Trapping in the specified successor tube ensures admissibility at every step. A diagonal subsequence gives labels on the entire bi-infinite orbit. Boundedness gives the same fiber solution as above. This proves surjectivity. Every word in (1) contains all letters, so the graph is strongly connected. Concatenating a list of all its finite paths using connecting edges gives a point with dense forward orbit. Its image gives one on \(\mathcal A\).

Uniform hyperbolicity follows directly. The vertical subbundle contracts by \(L\). Write \(b(q)\) for the lower left column in the derivative at \(q\). The invariant unstable line at \(q\in\mathcal A\) is spanned by \((1,s(q))\), where
\[
                s(q)=\sum_{j\ge1} D^{-j}L^{j-1} b(F^{-j}q).
\]
This is a bounded continuous field by uniform convergence and satisfies \(D s(Fq)=b(q)+L s(q)\). The angular coordinate expands by \(D\), giving uniform contraction for inverse iterates on the line.

## 5. Covering the whole attractor

Along each path the corrected slow coordinate \(Z_j=z_j-P_{e_j}(x_j)\) satisfies exactly
\[
                    Z_{j+1}=A Z_j+S_{e_j,i_j}.                    \tag{11}
\]
This identity is used on the path, with its chosen endpoint representatives. A globally single-valued corrected coordinate on the common arc is unnecessary. Boundedness implies \(Z_0\in K_+\).

In the other direction every point of \(K_-\) can be obtained for every prescribed present angle in \([1/4,3/4]\), with present state \(e_0=0\). Choose past states all zero and use the zero letters at the prefixes (2) in \(\sigma_0\) to realize the desired sequence of translations, starting with the most recent one. Future digits can realize the given angle independently, and future states are then determined. Since \(P_0=0\), the projection of the part of \(\mathcal A\) over this arc to \((x,z)\) contains
\[
                        [1/4,3/4]\times K_- .
\]
The projection on this coordinate patch is Lipschitz. Using separated sets in the interval and in \(K_-\) at the same scales gives
\[
                 \overline{\dim}_B\mathcal A
                      \ge 1+\overline{\dim}_B K_- .                 \tag{12}
\]

For an upper count at small radius \(r\), truncate the series for \(u_0,v_0\) after
\[
                  k=\left\lceil\frac{\log(1/r)}{\log(1/\tau)}\right\rceil
\]
terms, with error \(O(r)\). There are at most \(17D^k\) past path segments of this length, by choosing the starting letter and \(k\) digits. For each such segment the truncated coordinates are uniformly Lipschitz functions of \(x_0\in[0,1]\). Indeed \(x_{-j}\) is affine in \(x_0\) with slope \(D^{-j}\). The terms use \(C_{e_{-j+1}}(x_{-j+1})\) and \(H_{e_{-j}}(x_{-j})\) with weights \(\tau^{j-1}\). Their derivative bounds therefore sum uniformly, independent of \(k\). The present displacement \(P_{e_0}(x_0)\) also has a uniform Lipschitz bound. For each past segment use a mesh of size \(r\) in the angle and an \(r\)-cover of \(K_+\) for the corrected coordinate. This gives
\[
                   N_{C r}(\mathcal A)\le C D^k r^{-1} N_r(K_+).
\]
The bound takes account of all paths, including all visits to branch overlaps. Consequently
\[
              \underline{\dim}_B\mathcal A
                  \le 1+\frac1{100}+\underline{\dim}_B K_+ .        \tag{13}
\]
Since \(\log_2\lambda>127\), equations (5), (12), (13) give
\[
 \underline{\dim}_B\mathcal A\le 1.01+2.25+5/127<3.30,
 \qquad
 \overline{\dim}_B\mathcal A\ge 1+2.50-6/127>3.45 .
\]

## 6. Extension to a closed manifold

Identify the enlarged tube domain and its image with subsets of \(\mathbb R^8\) by using the first two Euclidean coordinates
\[
                  ((30+u)\cos(2\pi x),(30+u)\sin(2\pi x))
\]
and leaving \(v,z\) unchanged. All radii involved are bounded away from zero. This preserves dimensions and uniform hyperbolicity on the compact set. We still denote the resulting local embedding by \(F\) and its smooth inverse on the open image by \(G\).

Write \((X,Y)\in\mathbb R^8\times\mathbb R^8\). For a sufficiently small \(\kappa>0\) the following formula defines an embedding on a neighborhood of \(\overline{\mathcal U}\times\overline{B(0,1)}\):
\[
        f(X,Y)=\big(F(X)+\kappa Y,\ G(F(X)+\kappa Y)-X\big).        \tag{14}
\]
Indeed \(F(\overline{\mathcal U})\) is a compact subset both of \(\mathcal U\) and of the open domain of \(G\). Choose \(\kappa\) so the required tubes lie inside both, with \(\kappa\sup\|DG\|<1/2\) on the compact neighborhood used. Equation (14) is the composition
\[
 (X,Y)\mapsto(X,\kappa Y)\mapsto(X,\kappa Y+F(X))
 \mapsto(X-G(\kappa Y+F(X)),\,\kappa Y+F(X))
 \mapsto(\kappa Y+F(X),\,G(\kappa Y+F(X))-X).
\]
Each stage can be made a compactly supported smooth diffeomorphism of \(\mathbb R^{16}\) agreeing near the relevant compact set. Use the time-one flows of normal scaling, the two shears, and the rotation \((X,Y)\mapsto(Y,-X)\), respectively. Explicitly, the uncut vector fields in their respective coordinates are
\[
   (0,(\log\kappa)Y),\quad (0,F(X)),\quad (-G(Y),0),
   \quad \tfrac\pi2(Y,-X).
\]
For each field multiply by a smooth compactly supported cutoff equal to one on a neighborhood of all the corresponding intermediate paths of the compact set for times in \([0,1]\). For the local fields these paths lie inside the open domain because their argument is constant during the shear. Extending the cut-off fields by zero gives the required complete flows. Their composition extends by the identity near infinity to \(S^{16}\).

Use \(U=\mathcal U\times B(0,1)\). Formula (14) gives \(f(\overline U)\subset U\) and \(|Y_{\rm new}|\le |Y|/2\). Thus the maximal invariant set in \(\overline U\) is precisely \(\mathcal A\times\{0\}\), by applying the contraction from arbitrarily far in the past. The dynamics there is conjugate to \(F|_{\mathcal A}\), with the same dimensions.

Finally the derivative on that set is
\[
    \begin{pmatrix}DF_X&\kappa I\\0&\kappa DG_{F(X)}\end{pmatrix}.
\]
The old unstable line with zero normal part is invariant and uniformly expanded. To check the stable complement, write \((\zeta_j,\eta_j)\) for a tangent orbit and \(\Pi_j^u,\Pi_j^s\) for the projections onto the old unstable and stable bundles at \(F^j X\). Then \(|\eta_j|\le 2^{-j}|\eta_0|\) for \(j\ge0\). Define the stable subspace by
\[
 \Pi_0^u\zeta_0=
 -\sum_{j\ge0}
     (DF_X^{j+1}|_{E_X^u})^{-1}\Pi_{j+1}^u\,\kappa\eta_j .
\]
The series converges uniformly on unit vectors. It defines a continuous graph over the old stable space and all normal vectors. Forward iteration shifts the sum, proving invariance and giving \(|\Pi_n^u\zeta_n|\le C 2^{-n}|\eta_0|\). The stable projection satisfies the old contraction with a forcing of norm at most \(C2^{-j}|\eta_0|\) at step \(j\). Its exponential decay follows by summing the convolution of the two geometric bounds. This proves uniform hyperbolicity on the whole attracting set and completes the proof.


## References

- N. Jurga, *Box dimension of hyperbolic attractors / Question 5.2*, [arXiv:2102.04375](https://arxiv.org/abs/2102.04375) (2021).
- A. Banaji, *Self-affine sets with distinct lower and upper box dimensions*, [arXiv:2612.11237](https://arxiv.org/abs/2612.11237) (2026).
- T. Le, *Self-affine sets without box dimension*, [Hexagon 2612.04131v1](https://hexagonmath.org/pdf/2612.04131v1) (2026).
