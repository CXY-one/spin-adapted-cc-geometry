# Six-orbital spin-adapted RCCD / 六轨道自旋适配 RCCD

Four electrons in six spatial orbitals, with the reference coefficient normalized to one. The solution counts are for isolated complex roots at generic Hamiltonian parameters.

四电子、六空间轨道，参考态系数归一为一。下表的解数均指相应哈密顿量族在一般参数下的孤立复解数。

| Quantity / 计算量 | Result / 结果 |
|---|---:|
| Projective degree of the RCCD truncation variety / 截断簇射影次数 | **722,024** |
| Generic dense symmetric Hamiltonian / 一般稠密对称哈密顿量 | **13,280,615** |
| Generic self-adjoint block Hamiltonian with $H_{04}=0$ / 仅设 $H_{04}=0$ 的一般自伴分块哈密顿量 | **12,558,592** |
| Physical two-body Hamiltonian / 一般物理二体哈密顿量 | **$17{,}469 \le N_{\mathrm{phys}} \le 12{,}557{,}300$** |

## 中文

双激发振幅平方映射的仿射零纤维恰有**五个不可约分支**，维数分别为 18、18、18、16、16。三个最高维分支的约化射影次数分别为 6,752、400、28,464。次数为 6,752 的分支在一般点的重数为二。由此得到多重次数 $g_{19}=481{,}920$。再由一般基曲线的次数 42,368 和算术亏格 239,221 算得 $g_{20}=\deg V=722{,}024$，从而确定表中稠密与分块两种解数。[零纤维分类][fiber-zh] · [次数证明][degree-zh]

在物理二体模型中，参考态能量行和四激发到双激发的耦合块由同一组积分决定。支撑在三个虚轨道上的态给出四组切片，合计至少 $640+272+272+76=1{,}260$ 个边界根。配对态另给出至少 32 个。它们在同一族扰动中可以区分，故物理上界为 $12{,}558{,}592-1{,}292=12{,}557{,}300$。为求下界，我们在一组精确有理积分上跟踪了 32,768 条路径，将终点及其复共轭一并用 Krawczyk 区间算术认证，得到 **17,469 个互异非奇异仿射根**。每个根都能在积分的小扰动下延拓。[边界证明][physical-zh] · [区间认证日志][interval]

在一般物理模型中，能量无穷远处的根必须使一个六阶矩阵出现零特征值，或使三个特征值之和为零。这两个条件分别由六次和十次方程刻画。精确计数仍需确定这些位置的交重数，并处理有限能量处可能出现的图边界。Faulstich 与 Sverrisdóttir 在粒子与空穴对应的两个系统上分别数值找到 11,920,113 和 11,920,154 个根。两次相差 41 个，各自遗漏的数量仍未知。[谱判据][physical-zh] · [原文第 5.3–5.4 节][paper]

## English

The affine zero fiber of the quadratic doubles map has **five irreducible components** of dimensions 18, 18, 18, 16 and 16. The three largest components have reduced projective degrees 6,752, 400 and 28,464. The component of degree 6,752 has generic multiplicity two. These data give the multidegree $g_{19}=481{,}920$. A general section of the base locus is a curve of degree 42,368 and arithmetic genus 239,221. Its contribution gives $g_{20}=\deg V=722{,}024$, which determines the dense and block counts in the table. [Zero fiber][fiber-en] · [Degree calculation][degree-en]

In the physical model, the same integrals determine the reference energy row and the block that couples quadruples to doubles. Four cuts of the locus supported on three virtual orbitals account for at least $640+272+272+76=1{,}260$ boundary roots. Paired states account for at least 32 more. The roots persist in disjoint neighborhoods in a common deformation, giving the upper bound $12{,}558{,}592-1{,}292=12{,}557{,}300$. For the lower bound, we tracked 32,768 paths for one Hamiltonian with exact rational integrals. Joint interval Krawczyk certification of the endpoints and their complex conjugates isolated **17,469 distinct nonsingular affine roots**. These persist under small changes in the integrals. [Physical boundary][physical-en] · [Interval run][interval]

At an infinite-energy root of a generic physical system, a six-dimensional operator must have a zero eigenvalue or three eigenvalues summing to zero. These conditions have degrees six and ten, respectively. The exact physical count still depends on the intersection multiplicities there and on any graph boundary at finite energy. Faulstich and Sverrisdóttir reported 11,920,113 and 11,920,154 numerical roots in two systems related by particle–hole symmetry. Their counts differ by 41. How many roots either run missed remains open. [Spectral criterion][physical-en] · [Original paper, §§5.3–5.4][paper]

## Reproduction / 复现

The geometry of the base curve and the boundary deformation is proved in writing. Python verifies the algebraic certificates, Julia certifies the affine roots, and Lean checks finite identities and the final arithmetic. The saved runs cover 10 Python stages and 22 audited Lean declarations. [Python log][python] · [Julia log][interval] · [Lean audit][lean]

基曲线与边界扰动采用书面几何证明。Python 核验代数证书，Julia 认证仿射根，Lean 核验有限恒等式及最终算术。安装依赖后，在仓库根目录可分别复现这三项。[中文环境说明][guide-zh] · [Setup in English][guide-en]

~~~powershell
python reproduce.py --only python
python reproduce.py --only six-physical-lower
python reproduce.py --only lean
~~~

[fiber-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/docs/SIX_FIBER_ZH.md
[degree-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/docs/G20_ZH.md
[physical-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/docs/PHYSICAL_BOUNDARY_ZH.md
[fiber-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/docs/SIX_FIBER.md
[degree-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/docs/G20.md
[physical-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/docs/PHYSICAL_BOUNDARY.md
[interval]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/verification/six_physical_lower.log
[python]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/verification/python.log
[lean]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/verification/lean.log
[guide-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/README_ZH.md
[guide-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/93b826b60a7862819239da904d2e59ba19c81890/README.md
[paper]: https://arxiv.org/html/2601.16646v3
