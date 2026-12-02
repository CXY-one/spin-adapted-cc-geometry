# An effective degree formula outside the complete-intersection range

The following finite resultant formula computes the dense RCCD degree and the single projective degree for any $m$. It retains symbolic coefficient extraction. In the non-CI range the determinants can be prohibitively large; the six-orbital case is evaluated by [sectional adjunction](G20.md). It gives a way of specifying the general numbers without assuming the naive CI expression persists.

**Input.** Build $Q$ by the standard-word quotient or CAR multiplication described in `CCD.md`. Put $g_0=1$. For $i=1,\dots,D$, substitute a generic affine $i$-plane $x=b+Mv$ in $i$ generic linear combinations of the coordinates $(1,x,Q(x))$. Perform row operations on the coefficients of the $s$ quadrics. The bottom $i-r$ equations are affine linear, $r=\min(i,s)$; solve these and substitute into the remaining $r$ equations. All plane and hyperplane coefficients are independent indeterminates; work in their rational function field. The resulting affine quadrics $F_j(v)$ are now in $r$ variables. Denote their degree-two homogenizations by $F_j^h(U,V)$. Introduce fresh independent coefficients $a_0,\ldots,a_r$ and set

$$P_i(\epsilon,T)=\mathrm{Res}_{U,V}\big(F_j^h+\epsilon(V_j^2-U^2)\ (1\le j\le r),\quad TU-a_0U-\sum_j a_jV_j\big).$$

Write $p_i(T)$ for the coefficient of the **smallest** power of $\epsilon$ with nonzero polynomial coefficient. Then

$$\deg V=\deg_T p_D,\qquad \mathrm{CCdeg}_{\mathrm{sym}}=1+\sum_{i=1}^{D}\deg_T p_i.$$

This expression only requires a homogeneous multivariate resultant of known degrees, row elimination and coefficient extraction. For instance at $r=1$ the resultant is obtained simply by substituting the linear equation into the quadratic. It is important to keep the independent $a_j$ when taking the first nonzero coefficient; unconditional substitution $U=1$ before taking this limit loses the degree information.

**Proof.** General source and target hyperplanes cut the graph in its affine chart (the boundary has smaller dimension and each cut is base-point-free on the graph). The number of simple points is its mixed degree $g_i$. Over the generic punctured deformation the quadrics intersect in $2^r$ points counted with length: at the parameter value corresponding to the leading diagonal start system they intersect properly and transversely with no roots at infinity. After a finite Puiseux extension each point has projective coordinates normalized over the valuation ring with at least one unit. The resultant as a polynomial in the hyperplane coefficients is a parameter-dependent scalar times the product of their evaluations at the points, with multiplicity (the zero-dimensional Chow form, or resultant product formula). At every limit point at infinity, the evaluation has nonzero constant term independent of $T$, since the $a_j$ are independent of the deformation. At each finite limit it is a linear polynomial in $T$ with nonzero leading coefficient. Thus the first nonzero coefficient has degree the number of finite limits. Each specialization with finite limit solves the original equations and each simple affine solution lifts uniquely by the implicit function theorem. This proves the mixed degree formula. The last mixed degree is the degree of $V$ since the map has degree one on its chart. The symmetric incidence argument of `CCS.md` proves the sum formula.

## 中文

对所有 $m$，上式给出稠密 RCCD 与射影次数的有限结式公式。它在非完全交区间仍需做符号系数提取，六轨道的整数已由[基曲线伴随计算](G20_ZH.md)求得。第 $i$ 个混合次数的构造是先作一般仿射 $i$ 平面代换，再切 $i$ 个一般靶超平面。将四激发项的系数行化简，消掉 $i-r$ 个一次行后，仅余 $r=\min(i,s)$ 元的 $r$ 个二次式。对其齐次化加入 $\epsilon(V_j^2-U^2)$，与一般线性测量 $TU-a_0U-\sum a_jV_j$ 取齐次结式。取 $\epsilon$ 最低非零项的系数，再取它的 $T$ 次数，即为 $g_i$。

证明利用零维 Chow 形式的乘积公式。扰动后的一般纤维有 $2^r$ 点；在 Puiseux 域上选使至少一个坐标为单位的射影代表。趋于无穷远的点对最低项贡献非零且与 $T$ 无关的因子，趋于有限点的路径各贡献一个一次因子。原图的一般切片避开边界且横截，每个有限根唯一提升。于是此系数精确计数有限根。$g_D$ 给出射影次数，所有 $g_i$ 的和给出一般对称 CC degree。该表达式与五轨道以内已求值的闭式在实际计算量上差别很大。
