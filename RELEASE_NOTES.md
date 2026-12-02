# Six-Orbital Spin-Adapted RCCD / 六轨道自旋适配 RCCD

Four electrons in six spatial orbitals ($`k = 2, m = 6`$, i.e., $`n = 12`$ spin orbitals), with the reference coefficient normalized to one. All counts below are isolated complex roots at generic Hamiltonian parameters.

四电子、六空间轨道（$`k = 2, m = 6`$，对应 $`12`$ 个自旋轨道），参考态系数归一为 $`1`$。下表解数均指相应哈密顿量族在一般参数下的孤立复数解个数。

| Quantity / 计算量 | Result / 结果 |
| :--- | :---: |
| Projective degree of the RCCD truncation variety / 截断簇射影次数 | **722,024** |
| Generic dense symmetric Hamiltonian / 一般稠密对称哈密顿量 | **13,280,615** |
| Generic self-adjoint block Hamiltonian with $`H_{04}=0`$ / 仅设 $`H_{04}=0`$ 的一般自伴分块哈密顿量 | **12,558,592** |
| Physical two-body Hamiltonian / 一般物理二体哈密顿量 | **$`17{,}469 \le N_{\mathrm{phys}} \le 12{,}557{,}300`$** |

---

## 中文说明

双激发振幅平方映射的仿射零纤维恰好分解为**五个不可约分支**，维数依次为 18、18、18、16、16。其中三支最高维分支的约化射影次数分别为 6,752、400、28,464，而次数为 6,752 的超平面分支在一般点具有二重结构。由此直接算得缺损多重次数 $`g_{19} = 481{,}920`$。进一步结合一般无穷远基曲线的次数 42,368 与算术亏格 239,221，经吹起公式得出截断簇射影次数 $`g_{20} = \deg V = 722{,}024`$，从而精确锁定表中一般稠密对称（13,280,615）与仅设 $`H_{04}=0`$ 分块（12,558,592）两种解数。[零纤维分类][fiber-zh] · [次数证明][degree-zh]

在物理二体模型中，参考态能量行和四激发到双激发的耦合块源自同一组双电子积分。支撑在三个虚轨道上的态给出四组切片，合计至少贡献 $`640 + 272 + 272 + 76 = 1{,}260`$ 个边界根；配对态另给出至少 32 个。它们在同一族扰动中彼此分离，因此将物理上界从分块解数压低至 $`12{,}558{,}592 - 1{,}292 = 12{,}557{,}300`$。在下界方面，我们在一组精确有理积分上追踪了 32,768 条路径，并将终点与其复共轭一并做 Krawczyk 区间算术认证，隔离出 **17,469 个互异非奇异仿射根**；每个非奇异根在积分的小扰动下都可稳定延拓。[物理边界证明][physical-zh] · [区间认证日志][interval]

在一般物理模型中，能量无穷远处的根必然导致一个六阶算符出现零特征值，或者有三个特征值之和为零——这两个条件分别由六次与十次方程刻画。最终精确物理计数仍需确定这些奇异集合上的总交重数，并排查有限能量处可能出现的图边界。Faulstich 与 Sverrisdóttir 在粒子–空穴对称对应的两个系统上分别数值找到 11,920,113 与 11,920,154 个根（相差 41 个），两次求解各自遗漏的根数目前仍属开放问题。[谱判据证明][physical-zh] · [原文第 5.3–5.4 节][paper]

---

## English Summary

The affine zero fiber of the quadratic doubles map decomposes into **five irreducible components** of dimensions 18, 18, 18, 16, and 16. The three top-dimensional components have reduced projective degrees 6,752, 400, and 28,464, with the hyperplane component (degree 6,752) carrying generic multiplicity two. Together these yield the defective multidegree $`g_{19} = 481{,}920`$. On a general slice, the residual base locus at infinity is a curve of degree 42,368 and arithmetic genus 239,221; the blowup formula gives $`g_{20} = \deg V = 722{,}024`$, fixing both the dense symmetric (13,280,615) and $`H_{04}=0`$ block (12,558,592) counts in the table. [Zero-fiber classification][fiber-en] · [Degree calculation][degree-en]

In the physical two-body model, the same integrals determine both the reference energy row and the quadruple-to-double coupling block. Four cuts of the locus supported on three virtual orbitals account for at least $`640 + 272 + 272 + 76 = 1{,}260`$ boundary roots, and paired states account for at least 32 more. These persist in disjoint neighborhoods under a common deformation, yielding the upper bound $`12{,}558{,}592 - 1{,}292 = 12{,}557{,}300`$. For the lower bound, tracking 32,768 paths for one Hamiltonian with exact rational integrals and running joint Krawczyk interval certification on the endpoints and their complex conjugates isolated **17,469 distinct nonsingular affine roots**, each persisting under small integral perturbations. [Physical boundary proof][physical-en] · [Interval log][interval]

At an infinite-energy root of a generic physical system, a six-dimensional operator must have either a zero eigenvalue (degree 6) or three eigenvalues summing to zero (degree 10). Determining the exact physical count still requires the total intersection multiplicities along these loci and control of any finite-energy graph boundary. Faulstich and Sverrisdóttir reported 11,920,113 and 11,920,154 numerical roots in two particle–hole related systems (differing by 41); how many roots either monodromy run missed remains open. [Spectral criterion][physical-en] · [Original paper, §§5.3–5.4][paper]

---

## Reproduction / 复现

The geometry of the base curve and the boundary deformation is proved in writing. Python verifies the algebraic certificates, Julia certifies the affine roots, and Lean checks finite identities and the final arithmetic. The saved runs cover 10 Python stages and 22 audited Lean declarations. [Python log][python] · [Julia log][interval] · [Lean audit][lean]

基曲线与边界扰动采用书面几何证明。Python 核验全部 10 项代数证书，Julia 区间算术认证仿射根，Lean 核验有限恒等式及最终算术（共 22 条公理审计定理）。安装依赖后，在仓库根目录可分别复现这三项：[中文环境说明][guide-zh] · [Setup in English][guide-en]

```powershell
python reproduce.py --only python
python reproduce.py --only six-physical-lower
python reproduce.py --only lean
```

[fiber-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/docs/SIX_FIBER_ZH.md
[degree-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/docs/G20_ZH.md
[physical-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/docs/PHYSICAL_BOUNDARY_ZH.md
[fiber-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/docs/SIX_FIBER.md
[degree-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/docs/G20.md
[physical-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/docs/PHYSICAL_BOUNDARY.md
[interval]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/verification/six_physical_lower.log
[python]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/verification/python.log
[lean]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/verification/lean.log
[guide-zh]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/README_ZH.md
[guide-en]: https://github.com/CXY-one/spin-adapted-cc-geometry/blob/main/README.md
[paper]: https://arxiv.org/html/2601.16646v3
