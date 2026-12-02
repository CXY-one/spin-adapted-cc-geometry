# Degree 28,464 of the partial-transpose component

Let II denote the 18-dimensional affine component from the invertible pure block and the partial transpose. Its projectivization has degree **28,464**. We compute on an ordered incidence variety mapping to it with degree two. All spaces below are complex. [Zero-fiber classification](SIX_FIBER.md) · [中文证明](SIX_DEGREE_II_ZH.md)

## Recovering the ordered parameters

On the chart with invertible pure matrix, write $A$ as the determinant form on two by two matrices, with $A_{14}=1$, $A_{23}=-1$ and their transposes. The shear in the occupied basis removes the scalar shift of $A$ in the mixed block. Left and right changes of the two product factors reduce a generic pair of mixed factors to $l=I_2$ and $r=\operatorname{diag}(a,b)$. Indeed the first form is invertible and the remaining relative endomorphism has two distinct eigenvalues. A scalar in the normalization of $A$ can be absorbed by change of occupied scale. A shear only changes the coordinates of the occupied evaluations below. At this representative $M_{11}=a,M_{44}=b,M_{23}=b,M_{32}=a$. In the pencil $P(z,t)=z^2A+zt\,\operatorname{sym}(M)+t^2C$, the middle two by two block has zero diagonal and off-diagonal $-(2z-at)(2z-bt)/4$. The outer block has diagonal $at(z-t(a+b)/4),bt(z-t(a+b)/4)$ and off-diagonal $z^2-abt^2/4$. These entries follow from the two-plane equation. At the two roots of the middle entry the outer determinant, with $t=1$, is $-a(a-b)^3/16$ and $b(a-b)^3/16$, respectively. The outer block is never identically zero at a projective evaluation for general $a,b$. The pencil therefore has exactly two rank-two evaluations, and they have the same image $K\subset W$, of dimension two. [Symbolic check](../scripts/six_partial_transpose.py)

Choose the two evaluations as occupied coordinates, taking the columns $(a/2,1),(b/2,1)$. The new pure blocks are $P(a/2,1)$ and $P(b/2,1)$. They are apolar binary quadratic forms on $K$, meaning that their polar determinant $[A',C']$ is zero. The only nonzero entry of the new twisted mixed block is $M'_{32}=(a-b)^2/2$. Indeed $M'=abA/2+(a+b)\,\operatorname{sym}(M)/2+2C+(a-b)\,\operatorname{skew}(M)/2$. In particular the mixed block factors as an **ordered** rank-one tensor. Coordinate congruences preserve all these descriptions. Conversely, choosing two pure forms on $K$ with polar determinant zero and an arbitrary mixed rank-one tensor makes every sectional equation vanish. The irreducible incidence described below contains the dense representative above and has dimension 17 projectively, so its image is II. At a general image point the pencil recovers the two evaluations, then $K$, then the two ordered mixed factor lines. The only ambiguity is the ordering of the evaluations.

## The compact incidence

The parameter base is $B=(\mathbb P(U))^2\times\mathrm{Gr}(2,W)\times(\mathbb P(W))^2$, of dimension twelve. Write $u,v$ for the ordered occupied lines, $i,j$ for the mixed factor lines and $K$ for the virtual plane. Within $\mathrm{Sym}^2U$, let $T$ be the rank-two secant bundle of the two points $u^2,v^2$ on the Veronese conic. At $u=v$ it is the tangent span $uU$. It is the annihilator of the binary quadratic functional vanishing on $u,v$ with their multiplicities. Set $F_0=T\otimes\mathrm{Sym}^2K$ and $J=u\otimes v\otimes i\otimes j$ (all four factors here denote tautological lines).

The rank-six subbundle $F_0$ embeds in the amplitude space by its pure symmetric tensor. The mixed line $J$ maps there with symmetric part proportional to $(uv)\otimes(ij)$ and alternating part proportional to $(u\wedge v)\otimes(i\wedge j)$. The proportionality factors are fixed nonzero constants from the twisted coordinates. Modulo $F_0$ it may vanish. We resolve this line map before taking the rank-seven span; otherwise a boundary contribution would be counted incorrectly.

The pullback of the zero-fiber equations to this span has one equation, valued in the line $D=(\det U)^2(\det K)^2$. On distinct occupied lines, take $u,v$ as a basis. The mixed block is rank one and the remaining equation is the polar determinant of the two pure forms on $K$. This is a nondegenerate bilinear form on two three-dimensional spaces and defines an irreducible quadric in each fiber. On the compactified span the output continues to lie in $D$ by closedness. The restriction to $F_0$ always has a nonzero value somewhere in each fiber. In fact the secant or tangent span contains a binary quadratic of rank two, and tensoring it with an invertible binary form on $K$ has nonzero square in $D$ by the sectional equation. Thus the quadric divisor has no vertical components, including over the exceptional divisors below.

## Resolving the mixed line

Put $Z=\{u=v,\ i,j\subset K\}$, of codimension five. In a local frame let $v=u+t e$, with $e$ complementary. The secant is spanned by $u^2$ and $2ue+t e^2$, so the residue of $uv$ in $\mathrm{Sym}^2 U/T$ vanishes to order exactly two in $t$. Decomposing the symmetric and alternating outputs gives the following ideal of entries of the line map near $Z$:

$$\big(t^2,\ \operatorname{sym}(ij)\bmod\mathrm{Sym}^2K,\ t(i\wedge j)\big).$$

Off $Z$ the map is nonzero. Within $Z$ away from $i=j$ the ideal is the smooth center ideal: the symmetric residue detects the four normal virtual directions and the wedge detects $t$. Near $i=j$, take $K=\langle e_1,e_2\rangle$, $i=(1,x,P)$, $j=(1,x+d,R)$ where $P,R$ have two coordinates in $W/K$. Put $y=P+R$. Expanding the displayed entries, the ideal is exactly

$$(y_1,y_2,t^2,td,tP_1,tP_2,dP_1,dP_2,P_1^2,P_1P_2,P_2^2). \tag{1}$$

Indeed the two rows of mixed virtual terms are $y$ and $xy+dP$; the remaining symmetric block is $\operatorname{sym}(P(y-P))$. The wedge supplies $td$ and $t(y-2P)$. All other alternating terms are in the same ideal.

Blow up $Z$ and divide the entries by the exceptional factor once. In charts with pivot $y_i$ the residual ideal is the unit ideal. In the charts with pivot $s$ in $(t,P_1,P_2)$ it is $(s,d,y_1/s,y_2/s)$, by (1). Its zero set is a smooth codimension-four center $Z'$ over $Z_0=\{u=v,\ i=j\subset K\}$. More intrinsically it is the projectivization of the rank-three kernel of the normal derivative over $Z_0$, with directions $t,P$. Blowing up $Z'$ removes the remaining base ideal. Write $E_1$ for the total pullback of the first exceptional divisor, $E_2$ for the second. The resulting rank-seven subbundle $F$ of the trivial amplitude bundle has subbundle $F_0$ and quotient $J(E_1+E_2)$: dividing the line map by the common factors gives this subline in the quotient amplitude space. All previously specified bundles here are pulled back to the resolved base $\widetilde B$.

## Evaluating the degree

On the lines bundle $\mathbb P(F)$ put $h=c_1(\mathcal O(1))$. The divisor has class $2h+c_1(D)$. The projective bundle formula and generic covering degree two give

$$2\deg(\mathrm{II})=\int_{\widetilde B}\big(2s_{12}(F)+c_1(D)s_{11}(F)\big).$$

Here $s(F)=1/c(F)$. The output line has twice the weight $w_{\det U}+w_{\det K}$. Both summands of the integrand therefore have a common factor two. The script restores it before dividing the resulting covering degree. It evaluates the integral by pushing the two exceptional corrections onto their smooth centers and then localizing. For clarity, let $P(Y)$ denote the integrand with the line root $Y=c_1(J)$ left variable. On a blowup of a codimension-$c$ center with normal bundle $N$, replacing $Y$ by $Y+E$ adds the integral on that center of

$$\sum_{k=c}^{12}(-1)^{k-1}\,[z^k]P(Y+z)\,s_{k-c}(N).$$

This follows from $E|_E=-c_1(\mathcal O_{\mathbb P(N)}(1))$. At a fixed point of $Z'$, $Y$ in the second correction is $c_1(J)$ plus the weight of the first exceptional pivot.

The weights for the calculation can be read directly from (1). At $Z$ its normal consists of $t$ in the occupied tangent and the two copies of the motions of $i,j$ into $W/K$. Over $Z_0$ the projective pivot is one of $t,P_1,P_2$. If its weight is $p$, the normal of $Z'$ has weights $p$, the virtual tangent moving $j$ away from $i$ within $K$, and the two weights of $\operatorname{Hom}(i,W/K)$ minus $p$. Its tangent directions are those of $Z_0$ and the other two pivot weights minus $p$. The secant fiber weights are $2w_u,2w_v$ at distinct lines and $2w_u,w_u+w_{\rm other}$ at a repeated line. These rules, together with the ordinary projective and Grassmannian Euler factors, specify the whole finite sum.

The base integral, the first correction and the second correction are $365120,-217056,-91136$. Their sum is $56928$. Dividing by the two orderings gives **28,464**. The script checks these three integers separately with three choices of torus characters. [Exact localization](../scripts/six_partial_transpose.py)
