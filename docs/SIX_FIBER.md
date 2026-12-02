# The six-orbital doubles zero fiber

Over $\mathbb C$, the affine zero fiber $Z=Q^{-1}(0)\subset\mathbb A^{36}$ has **five irreducible components**. Their dimensions are **18, 18, 18, 16, 16**. The component supported on a virtual hyperplane has generic scheme multiplicity two. The other four components are generically reduced. The projective degree of the six-orbital truncation variety is **722,024**, the generic dense symmetric RCCD degree is **13,280,615**, and the generic physical two-body degree is at most **12,557,300**. [Final multidegree](G20.md) The exact physical integer remains open. [中文证明](SIX_FIBER_ZH.md)

## 1. A two-plane equation

Let $W$ be the four-dimensional virtual space and regard amplitude tensors as forms on $W^*$. Write a double amplitude in the two occupied rows $X,Y$ as

$$X^tAX+X^t B Y+Y^t C Y.$$

$A,C$ are symmetric. Set $S=(B+B^t)/2$, $K=(B-B^t)/2$, fix $\eta^2=-3$, and put $M=S+\eta K$. This is an invertible linear change of the sixteen ordered mixed coordinates. For $p,q\in W^*$, write $A_{pq}=p^tAq$ and define

$$[A,C]_{pq}=A_{pp}C_{qq}+A_{qq}C_{pp}-2A_{pq}C_{pq}.$$

The twenty equations of $Z$ say that, identically in $p,q$,

$$2[A,C]_{pq}=M_{pp}M_{qq}-M_{pq}M_{qp}. \tag{1}$$

To obtain (1), project the virtual space onto two coordinates by $p,q$. In the two-virtual-orbital Fock basis the single quadruple coefficient is $[A,C]_{pq}-\tfrac12\det(M|_{p,q})$. The mixed determinant is $\det(S|_{p,q})-3K_{pq}^2$. The script checks the coefficient identity symbolically in all ten amplitudes against CAR multiplication. Virtual substitution commutes with multiplication in the excitation ring. The restrictions detect the entire $S_{22}W$ output since they form a nonzero equivariant map out of an irreducible module. Equivalently these sections are the quadrics on decomposable bivectors, with just the Plücker relation in degree two. Thus coefficient comparison gives the same equation *space*, including its scheme structure. [Fock model](../scripts/fock.py) · [Exact checks](../scripts/six_fiber.py)

An occupied change of basis makes the first pure matrix any evaluation of the binary quadratic $A(s,t)=s^2 A+stS+t^2 C$. The connected group $\mathrm{GL}_2$ preserves each irreducible component. On a dense open of each component we can therefore use the fixed first row to attain its maximal occupied rank. Krull's height theorem gives dimension at least $36-20=16$ for every component.

## 2. The two components with an invertible pure matrix

Fix invertible $A$. Write $W^*=P\otimes T$ with $\dim P=\dim T=2$ so that the quadric $A_{xx}=0$ is the Segre surface. Its two rulings consist of the planes $p\otimes T$ and $P\otimes t$. The map $C\mapsto[A,C]$ is injective whenever $\operatorname{rank} A\ge3$. In a basis with $A=\operatorname{diag}(I_r,0)$, the diagonal two-plane tests give $C_{ii}+C_{jj}=0$ for $i,j\le r$ distinct and $C_{jj}=0$ for $j>r$. Polarizing the test with a unit index distinct from $j,k$ gives $C_{jk}=0$ in the kernel.

The quadrics on bivectors restrict surjectively onto two independent binary-quartic spaces on the rulings. Indeed the ruling Plücker images are Veronese conics in the two complementary planes from $\bigwedge^2(P\otimes T)=(\mathrm{Sym}^2 P\otimes\det T)\oplus(\det P\otimes\mathrm{Sym}^2 T)$. Quadrics on each plane restrict onto binary quartics. The Plücker relation vanishes on both. The common kernel has dimension $20-5-5=10$ and contains the ten-dimensional image of $[A,-]$. Thus an $M$ admits a unique $C$ precisely when its two ruling determinants vanish.

Put $f(p,t)=M(p\otimes t,p\otimes t)$, of bidegree $(2,2)$. The determinant condition on $p\otimes T$ says the discriminant of the binary quadratic in $t$ is the square of twice the skew entry of $M$ on that plane. The other ruling gives the same assertion in $p$. A nonzero $f$ splits over each of $\mathbb C(p)$ and $\mathbb C(t)$ in the other variable, including the repeated-root case. By Gauss's lemma and bihomogeneous factorization, each irreducible factor has both degrees at most one. Factors of degree $(1,0)$ and $(0,1)$ can be paired, so $f=l(p,t)r(p,t)$ with bilinear $l,r$, equivalently $l,r\in W$. The symmetric part of $M$ is determined by $f$ modulo a scalar multiple of $A$, the defining quadric of the Segre surface.

Let $L=l\otimes r$, and in product coordinates put $(\tau L)_{ij,kl}=L_{il,kj}$ (transpose in the $T$ indices). Both give the prescribed $f$. On each ruling the skew entry is a binary quadratic with prescribed square, hence has just two choices of sign unless zero. Transposing $L$ changes both signs, and $\tau$ changes just one. The two restrictions determine a skew form by the exterior-square decomposition above. These operations account for all sign choices, also when a restriction vanishes. For $f=0$ both skew restrictions vanish and $M$ is a multiple of $A$. It follows that the full invertible-$A$ chart is the union of the two families

$$\mathrm{I}:\quad M=\lambda A+l\otimes r,\qquad
  \mathrm{II}:\quad M=\lambda A+\tau(l\otimes r). \tag{2}$$

Here and below component labels denote closures. For fixed $A$ each family is irreducible of dimension eight. Rank-one tensors have dimension seven and $\lambda$ adds one. For general $l,r$ the two distinct irreducible bilinear factors of $f$ recover them up to rescaling and interchange. Both skew restrictions are nonzero there, so the two sign patterns give distinct families. Varying $A$ adds ten dimensions under the congruence action of the connected group $\mathrm{GL}_4$. The rank-one family is intrinsic, and changing product coordinates permutes the two rulings at most; the relative sign distinguishing II is preserved. This gives two irreducible components of dimension 18. On both, $(M-M^t)\wedge(M-M^t)=0$ as a skew form. For II, changing one ruling sign preserves the wedge square: generators of the two exterior-square summands wedge to zero since the corresponding planes share the line $p\otimes t$.

## 3. Maximal occupied rank three

Write the radical of $A$ as $\mathbb C e$ and choose a three-dimensional nondegenerate complement. From $\det(A+zS+z^2 C)\equiv0$ the coefficient of $z$ gives $M_{ee}=0$. Substituting $q=e$ in (1) then gives $2A_{pp}C_{ee}=-M_{pe}M_{ep}$. The rank-three quadratic $A_{pp}$ is irreducible. Thus $C_{ee}=0$ and either $M(-,e)=0$ or $M(e,-)=0$.

If both vanish, polarizing (1) once in $e$ gives $A_{qq}C_{pe}=A_{pq}C_{qe}$ on the complement. Nondegeneracy implies $C(-,e)=0$. All amplitudes are supported on the same three-dimensional virtual hyperplane. This is the irreducible component **H** of dimension $3+15=18$ from the five-orbital fiber. A general tensor there recovers its virtual hyperplane from its contractions. It is distinct from I and II, on which a pure matrix is generically invertible. [Five-orbital proof](CCD.md)

In the remaining case choose $M(e,-)=0$ and $u=M(-,e)\ne0$. The coefficient of $z^2$ in the determinant, by the Schur complement, gives $u^t A_3^{-1}u=0$ because $S(-,e)=u/2$ and $C_{ee}=0$. Here $A_3$ is the nondegenerate three-dimensional block. Witt coordinates take $e=e_4$, $u=e_1^*$ on the complement, and $A_{12}=A_{21}=A_{33}=1$ with all other entries zero. Equation (1) has the following entire slice, with $a,b,c,d,h$ free:

$$M=\begin{pmatrix}a&b&c&1\\4d&0&4h&0\\0&-8h&4d&0\\0&0&0&0\end{pmatrix},\qquad
 C=\begin{pmatrix}
2da&db&dc+ha&d\\
db&16h^2&h(b-8d)&0\\
dc+ha&h(b-8d)&4d^2+2hc&h\\
d&0&h&0
\end{pmatrix}. \tag{3}$$

For verification, equate in (1) all monomials containing $p_4$ or $q_4$. They give a linear system in the nine upper entries of $M$ and the last column of $C$. Row reduction leaves precisely $M_{11},M_{12},M_{13},C_{14},C_{34}$. The remaining equations uniquely determine the six entries of $C_3$, giving (3). The exact script performs both eliminations, checks $\det A(1,z)\equiv0$, and obtains $\det(M-M^t)=144h^2$. Transposition supplies the other orientation. For fixed $A$ the nonzero isotropic $u$ vary in an irreducible two-dimensional cone, with five further free parameters at each $u$. The orthogonal group is transitive on these $u$ (its connected special orthogonal subgroup suffices). Varying $A$ over its nine-dimensional rank-three orbit gives an irreducible family of dimension $9+2+5=16$ for each orientation. A general member has invertible skew part, so neither family lies in I, II or H. Their left and right radical conditions distinguish their dense rank-three loci. They give **two distinct 16-dimensional components**. [Exact elimination](../scripts/six_fiber.py) · [Formal sectional identity](../lean/SixOrbital.lean)

## 4. Excluding further components

For fixed $A,S,C$, (1) gives the square of the alternating entry on every virtual two-plane. Two possible skew forms therefore agree up to a *global* sign: the product of their sum and difference vanishes on the irreducible Grassmannian, and decomposable bivectors span $\bigwedge^2 W^*$. The projection forgetting the skew part has finite fibers.

Suppose the generic rank of the entire occupied family $A(s,t)$ is two. Saturate its image in $W\otimes\mathcal O_{\mathbb P^1}$ to a subbundle $E=\mathcal O(-a)\oplus\mathcal O(-b)$ with $a\ge b\ge0$. Symmetry and local splitting imply that the family is a section of $\mathrm{Sym}^2E(2)$: in an adapted frame its rows and columns outside $E$ vanish. Its nonzero determinant in $(\det E)^2(4)$ gives $a+b\le2$. The dimension of possible subbundles is at most $h^0(E^*\otimes W)-h^0(\operatorname{End} E)$ by counting injections modulo automorphisms. Adding the dimension of the sections gives the following bounds.

| $(a,b)$ | Subbundles | Sections | Total |
|---|---:|---:|---:|
| $(0,0)$ | 4 | 9 | 13 |
| $(1,0)$ | 8 | 6 | 14 |
| $(2,0)$ | 11 | 4 | 15 |
| $(1,1)$ | 12 | 3 | 15 |

In rank one the image is $\mathcal O(-a)$ with $a\le1$, giving at most $4(a+1)-1+(3-2a)\le8$. Rank zero gives the origin. Finite fibers preserve these dimension bounds. Since every component has dimension at least 16, the five components already listed exhaust the underlying zero fiber. This describes its minimal primes set-theoretically; possible embedded scheme structure along component intersections is a separate question.

An independent dimension certificate uses the original Fock quadrics. Fix $A=\operatorname{diag}(I_r,0)$ and write the system as $L_A C+Q_B(B)=0$. Congruence exhausts rank $r$. Quotient by the image of the rational matrix $L_A$ and restrict $B$ to a rational linear $n$-plane. The degree-$d$ Macaulay matrix consists of all monomial multiples of the resulting quadrics in degree $d$.

| $r$ | $\operatorname{rank}L_A$ | $n$ | $d$ | Column rank modulo 101 | Upper bound for the stratum |
|---|---:|---:|---:|---:|---:|
| 0 | 0 | 9 | 4 | 495 / 495 | 17 |
| 1 | 6 | 8 | 4 | 330 / 330 | 16 |
| 2 | 8 | 8 | 5 | 792 / 792 | 17 |
| 3 | 10 | 7 | 4 | 210 / 210 | 18 |
| 4 | 10 | 8 | 5 | 792 / 792 | 18 |

Each full-rank minor modulo 101 is nonzero over $\mathbb Q$. All degree-$d$ monomials therefore lie in the sliced ideal in characteristic zero, so the slice meets the cone only at the origin. The mixed locus has dimension at most $16-n$ by the projective dimension theorem. The last column adds $10-\operatorname{rank}L_A$ free entries of $C$ and the rank-$r$ orbit dimension $r(9-r)/2$. [Rebuild the matrices](../scripts/six_fiber.py)

## 5. Multiplicities and degrees at infinity

Tests on twenty virtual two-planes spanning the dual quadratic Plücker space give Jacobian ranks $18,18,20,20$ on I, II and the two exceptional components. These attain their codimensions and prove generic smoothness there. Along H, grade the input and output by the number of indices in the fourth virtual direction. The three output dimensions are $6,8,6$ (the terms of the quadratic Plücker space with zero, one and two such indices). Only three input coordinates have two such indices. Hence the Jacobian rank is at most $6+8+3=17$. At a rational hyperplane point the rank is 17 and adjoining $Q(v)$ for a kernel vector $v$ raises it to 18. This is an open condition where the Jacobian has constant rank, so it holds generically on H. [Rational witnesses](../scripts/six_fiber.py)

At a general smooth point of the support of H, seventeen independent equations cut out a smooth 19-fold. H is a smooth divisor in it with local parameter $z$. The remaining equations vanish to order at least two in $z$, by the rank bound along H. If they all vanished to order three, every tangent vector to the 19-fold would lift through order two in the full system: in the original quadratic coordinates the lifting equation is $Jw=-Q(v)$. The rank witness excludes that lift. Locally at the generic point the residual ideal is $(z^2)$, proving multiplicity **two**.

To compute the reduced degree of H, let $T$ be the tautological virtual hyperplane bundle on $\mathbb P^3$, with quotient $\mathcal O(1)$ of class $t=c_1(\mathcal O(1))$. Put $E=3\,\mathrm{Sym}^2 T\oplus\bigwedge^2 T$ (three copies) and $F=\mathrm{Sym}^2(\bigwedge^2 T)$. On the lines bundle $\mathbb P(E)$ the six fiber equations form a regular section of $F(2H)$, where $H=c_1(\mathcal O_{\mathbb P(E)}(1))$. This follows locally from the five-orbital prime complete intersection. The projection to the component is generically one-to-one by minimal virtual support. Therefore its degree is

$$\int_{\mathbb P(E)} H^{17}c_6(F(2H))
 =\sum_{j=0}^3 2^{6-j}\int_{\mathbb P^3} c_j(F)s_{3-j}(E)=6752.$$

Indeed $s(E)=1+14t+92t^2+376t^3$ and $c(F)=1-8t+30t^2-60t^3$ on $\mathbb P^3$. The script obtains these from $[T]=4-[\mathcal O(1)]$.

Component I has degree **400**. Shearing the occupied basis removes $\lambda A$ in (2), leaving $C=0$ by (1). Parameterize the distinguished occupied line $\ell$ carrying the pure block and the two ordered lines of the mixed rank-one tensor over $\mathbb P^1\times\mathbb P^3\times\mathbb P^3$. The corresponding amplitudes form a rank-eleven bundle $V$ with kernel $\ell^2\otimes\mathrm{Sym}^2W$ and quotient the mixed line $\mathcal O(0,-1,-1)$. Indeed the mixed block modulo the pure block carries $\ell\otimes(U/\ell)=\det U$ and its twisted matrix $M$ is defined up to this common factor. $\mathbb P(V)$ maps birationally onto I. Generically the occupied line is unique: two distinct scalar shifts making an invertible $A$ into a difference of rank-one tensors would give rank at most two. The mixed tensor then recovers its two ordered lines. Integrating $s_7(V)$ gives the coefficient of $x y^3 z^3$ in $(1-2x)^{-10}(1-y-z)^{-1}$, namely $20\binom63=400$.

Component II has reduced degree **28,464**. Its two rank-two occupied evaluations recover the same virtual plane. Resolving the mixed line over the ordered evaluations gives an intersection number of 56,928 and a generic covering degree of two. [Degree computation](SIX_DEGREE_II.md)

## 6. RCCD degrees

Write $\Gamma$ for the graph of the rational map $[u:x]\mapsto[u^2:ux:Q(x)]$, with source and target hyperplane classes $H,L$. Its mixed degrees are $g_i=\int_\Gamma H^{D-i}L^i$. For $m=6$, $g_i=2^i$ for $0\le i\le18$: the infinity hyperplane of a general source $i$-plane misses the 17-dimensional projectivized base in $\mathbb P^{35}$, and general target cuts miss its remaining infinity image. For $i\ge20$ all $g_i=g_{20}$. Row reduction leaves $i-20$ independent affine linear equations besides the $36-i$ source cuts, and the same twenty equations $Q_j+$ generic affine linear form on a general affine 20-plane. The remaining coefficients are free after the invertible row operations. [General slicing formula](RESULTANT.md)

For $i=19$ the infinity $\mathbb P^{18}$ meets the three top-dimensional supports transversely at general points. The base ideal on the source is locally $(u,Q)$ there, since some $x_j$ is a unit. On the slice it is generated by a regular sequence, with length respectively $1,1,2$ on I, II, H, by the preceding local descriptions. Nineteen general target equations generate this ideal at each of the finitely many base points by Nakayama's lemma. Elsewhere the general cuts avoid infinity. Bézout thus gives the exact reduction

$$a=g_{19}=2^{19}-2(6752)-400-28464=481920.$$

The two hyperplane classes on the irreducible projective graph are nef. Log-concavity $g_{19}^2\ge g_{18}g_{20}$ gives $b=g_{20}=\deg V\le885951$. [Huh, Theorem 21](https://arxiv.org/abs/1008.4749)

**The block count for any orbital number.** For a generic self-adjoint matrix with just $H_{04}=0$, the affine RCCD degree is $1+\sum_{i=0}^{D-1}g_i$. To see this, work on the graph blowup, or pull all bundles back to a resolution. With $\psi=[\psi_0:\psi_2:y]$ its target vector, write $(\psi_0,\psi_2)=\lambda(u,x)$ and $u=e\lambda$. Here $e$ is the exceptional section of $\mathcal O(2H-L)$: dividing the quadratic coordinates by their common base-ideal factor $e$ gives $\psi$, and the ideal locally contains $u$ along the base. This also gives the global section $\lambda$ of $\mathcal O(L-H)$. The vector $(e,x)$ is nowhere zero as a twisted vector, since $x=0$ only above the reference point, away from the base. It defines a line $\mathcal O(-H)$ in $V_0=\mathcal O(H-L)\oplus\mathcal O^D$.

For block parameters $\alpha,\ell,A_{22},C_{24}$, take the section of $(V_0/\mathcal O(-H))\otimes\mathcal O(L)$ induced by

$$(\alpha u+\ell x,\ \ell^\sharp\psi_0+A_{22}\psi_2+C_{24}y).$$

Here $\ell^\sharp$ is the Gram adjoint. On $u=1$ the section is exactly the matching of the energy and doubles rows. The parameters span the fiber everywhere. If $y\ne0$, $C_{24}$ supplies arbitrary doubles after prescribing the first coordinate. If $\psi_2\ne0$, a self-adjoint $A_{22}$ does the same. In the remaining case $\psi$ is pure reference, and $\alpha,\ell$ suffice. Incidence dimension therefore excludes boundary solutions generically and generic smoothness makes the affine zeros simple. The top Chern number counts them. The untwisted quotient has total Chern class $(1+H-L)/(1-H)$. Twisting and expanding its top class gives $2H^D+\sum_{i=1}^{D-1}H^i L^{D-i}$, as claimed. A physical specialization can have at most this many isolated roots counted with multiplicity, by persistence under perturbation of a square system.

Inserting $a=481920$ and $b=722024$ into the dense and block formulas gives

$$N_{\rm dense}=2^{19}-1+a+17b=13{,}280{,}615,\qquad
N_{\rm block}=2^{19}+a+16b=12{,}558{,}592.$$

Direct six-orbital interval certification gives the physical lower bound $17{,}469$. The sectional genus gives $b=g_{20}=722024$. [Evaluation](G20.md) The three-virtual and paired boundary certificates deduct at least 1,292 roots from the block count. [Physical bound](PHYSICAL_BOUNDARY.md)

### A physical threefold at infinite energy

For a decomposable $w\in\bigwedge^2W$, let $y=v_2(w)$ be the virtual plane occupied by both up and down spins. Write $\ell,C_{24}$ for the reference row and the lowering block of the same physical transfer. Then $Q(C_{24}y)=\tfrac12(\ell C_{24}y)y$. At a coordinate paired state the script checks the polarized matrix identities for all 36 lowering coefficients. The complex orthogonal virtual group is transitive on nondegenerate two-planes. Homogeneity and density extend the identity to the entire Grassmannian. The physical equations after removing the infinity fiber twice thus vanish on $\ell C_{24} v_2(w)=0$. [Exact physical check](../scripts/six_fiber.py)

In Plücker $\mathbb P^5$ this is the intersection of the Klein quadric and a second quadric. At the integral witness with seed 43 the determinant of the pencil of their Hessians is a squarefree sextic. A common singular point would lie in a pencil kernel and would force the determinant derivative there to vanish, by the adjugate formula and isotropy for the Klein quadric. Thus generic physical integrals give a smooth $(2,2)$ complete-intersection threefold of Plücker degree four and paired-state Veronese degree $4\cdot2^3=32$. The residual energy pencil has generic transverse length four there. The total excess contribution on the saturated graph remains open. [Paired boundary proof](PHYSICAL_BOUNDARY.md) Normality and Cohen–Macaulayness of the truncation variety outside the complete-intersection window also remain open. [Original monodromy counts](https://arxiv.org/html/2601.16646v3)
