# 自旋适配耦合簇的代数几何：完全交边界、六轨道精确次数与一般 CC Degree

> **本仓库系统研究了 Faulstich 与 Sverrisdóttir（[arXiv:2601.16646v3](https://arxiv.org/abs/2601.16646v3)）提出的自旋适配耦合簇理论，解决了原文留下的多项核心代数几何问题：**
>
> * **四电子双激发（RCCD）**：证明截断簇是完全交**当且仅当空间轨道数 $`m = 4`$ 或 $`5`$**；从几何上严格导出原文中的物理复解数 **20** 与 **998**；进一步攻克非完全交的六轨道情形，精确算出射影次数 **722,024**、一般对称矩阵解数 **13,280,615**、$`H_{04} = 0`$ 分块解数 **12,558,592**，并将物理二体解数严格框定在 **17,469 至 12,557,300** 之间。
> * **一般单激发（RCCS）**：将原文只做到单电子对（$`k = 1`$）的结果推广到任意 $`1 \le k < m`$，给出一般对称矩阵与物理二体哈密顿量两类模型下的精确有限求和公式。

**耦合簇代数几何三部曲**：
[无自旋四电子 CCD（FGNP，arXiv:2602.16580v2）](https://github.com/CXY-one/four-electron-ccd-conjectures) · [Grassmannian 图理想（BSS，arXiv:2310.15474）](https://github.com/CXY-one/bss-conjecture-14) · **自旋适配 RCCD 与 RCCS（本仓库）**

[English Guide (`README.md`)](README.md) · [六轨道发布说明 (`RELEASE_NOTES.md`)](RELEASE_NOTES.md) · [四电子 RCCD 证明 (`docs/CCD_ZH.md`)](docs/CCD_ZH.md) · [六轨道五分支分类 (`docs/SIX_FIBER_ZH.md`)](docs/SIX_FIBER_ZH.md) · [六轨道次数 722,024 (`docs/G20_ZH.md`)](docs/G20_ZH.md) · [六轨道物理边界 (`docs/PHYSICAL_BOUNDARY_ZH.md`)](docs/PHYSICAL_BOUNDARY_ZH.md) · [一般 RCCS 证明 (`docs/CCS_ZH.md`)](docs/CCS_ZH.md) · [文献核对 (`docs/SOURCE_AUDIT.md`)](docs/SOURCE_AUDIT.md)

---

## 一、研究背景与核心问题

在量子化学实际计算中，闭壳层体系通常采用**自旋适配**（$`\mathrm{SU}(2)`$ 单态）耦合簇方法（RCCS / RCCD），而不是维度庞大的无自旋轨道版本。Faulstich 与 Sverrisdóttir 在 [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) 中结合激发环构造（Price–Stelzer–Sverrisdóttir，[arXiv:2601.06295](https://arxiv.org/abs/2601.06295)），证明单态多电子空间的维数恰好等于 Narayana 数 $`N(m+1,k+1)`$，从而把同伦求根需要追踪的路径数降低了好几个量级。

不过，这篇奠基论文在数学上留下了三个关键问题没有解决：

1. **四电子 RCCD 何时是完全交？六轨道到底有多少解？** 在无自旋四电子 CCD 中，截断簇直到 $`n = 12`$ 个自旋轨道都还是完全交（见姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures)）。换到自旋适配情形后，同样有 $`12`$ 个自旋轨道的 **$`m = 6`$ 空间轨道（即全电子 $`\mathrm{LiH}`$ 与冻核 $`\mathrm{H_2O}`$）还能保持完全交吗？它的精确射影次数和解数是多少？**
2. **五轨道里少掉的 26 个解去了哪里？** 按一般对称矩阵公式算，$`m = 4, 5`$ 的复数解分别有 **21** 个和 **1,087** 个；即使按 Slater–Condon 规则设参考态与四激发之间的耦合项 $`H_{04} = 0`$，$`m = 5`$ 也还有 **1,024** 个解。但原文表 1 给出的数值解数只有 **20** 和 **998**，五轨道上消失的 **26** 个解从何而来？
3. **多电子对（$`k \ge 2`$）的 RCCS 解数怎么算？** 原文证明了单激发截断簇是 Grassmannian 的二次 Veronese 嵌入 $`\nu_2(\mathrm{Gr}(k,m))`$，但只算出了单电子对（$`k = 1`$）时的精确解数 $`2^m - 1`$，对所有 $`k \ge 2`$ 都是空白。

---

## 二、主要结论

### 1. 四电子自旋适配 CCD（$`k = 2`$，空间轨道数 $`m \ge 4`$）

考虑由参考态、双激发和四激发张成的射影空间 $`\mathbb{P}(\mathbb{C} \oplus R_2 \oplus R_4)`$。这里共有 $`D = (m-2)(2m-3)`$ 个双激发振幅，四激发项给出 $`s = N(m-1,3) = \frac{(m-1)(m-2)^2(m-3)}{12}`$ 个二次方程。我们证明：

> **四电子自旋适配 CCD 截断簇 $`V_{\{2\}}^{\mathrm{SU}(2)}`$ 是完全交（概形意义下），当且仅当空间轨道数 $`m = 4`$ 或 $`5`$。**

对任意 $`m \ge 4`$，截断簇的齐次素理想都是饱和理想 $`(uy - Q(t)) : u^\infty`$。在 $`m = 4`$ 和 $`5`$ 时，这 $`s`$ 个二次方程本身就生成整个素理想，对应的齐次坐标环既是正规环，也是 Cohen–Macaulay 环。

与无自旋四电子 CCD 不同，**自旋适配情形在 $`m = 6`$（$`12`$ 个自旋轨道）就已经不再是完全交**。尽管如此，通过对六轨道零纤维五个不可约分支的完整分类，并算清无穷远基曲线的次数和算术亏格，我们仍然精确求出了六轨道截断簇的射影次数（**722,024**），以及一般对称矩阵（**13,280,615**）和 $`H_{04} = 0`$ 分块模型（**12,558,592**）的精确复解数。

下表统计固定参考态下的一般孤立复数解个数。表中“物理二体模型”对应量子化学中的标准单/双电子积分哈密顿量（单电子积分 $`h_{pq}`$ 对称，空间双电子积分 $`v_{pqrs}`$ 满足八重指标对称，并在复数域上取一般参数）：

| 空间轨道数 $`m`$ | 双激发数 $`D`$ / 四激发数 $`s`$ | 仿射零纤维维数 $`\dim Q^{-1}(0)`$ | 截断簇射影次数 | 一般对称矩阵 | 仅设 $`H_{04} = 0`$ | 物理二体模型 | 是否完全交 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **$`4`$** ($`n=8`$) | $`10 / 1`$ | $`9`$（不可约） | **$`2`$** | **$`21`$** | **$`20`$** | **$`20`$** | **是**（光滑二次超曲面、正规、CM） |
| **$`5`$** ($`n=10`$) | $`21 / 6`$ | $`15`$（不可约） | **$`64`$** | **$`1{,}087`$** | **$`1{,}024`$** | **$`998`$** | **是**（素完全交、正规、CM） |
| **$`6`$** ($`n=12`$) | $`36 / 20`$ | **$`18`$**（五个分支） | **$`722{,}024`$** | **$`13{,}280{,}615`$** | **$`12{,}558{,}592`$** | **$`17{,}469`$ 至 $`12{,}557{,}300`$** | **否**（五分支零纤维） |
| **$`\ge 7`$** ($`n \ge 14`$) | $`D(m) / s(m)`$ | $`\ge \binom{m-1}{2}`$ | 尚未确定 | 尚未确定 | 尚未确定 | 尚未确定 | **否**（单占据子空间 $`L_1`$ 破坏完全交） |

> **六轨道（$`m = 6`$）的结果边界与遗留问题（详见 [RELEASE_NOTES.md](RELEASE_NOTES.md)）：**
> * **已精确算出**：零纤维全部五个不可约分支（维数分别为 $`18, 18, 18, 16, 16`$）、第 19 个多重次数 $`g_{19} = 481{,}920`$、射影次数 $`b = g_{20} = \deg V = \mathbf{722{,}024}`$，以及由此推出的一般对称解数 $`1{,}006{,}207 + 17 b = \mathbf{13{,}280{,}615}`$ 和 $`H_{04} = 0`$ 分块解数 $`1{,}006{,}208 + 16 b = \mathbf{12{,}558{,}592}`$（见 [docs/SIX_FIBER_ZH.md](docs/SIX_FIBER_ZH.md)、[docs/SIX_DEGREE_II_ZH.md](docs/SIX_DEGREE_II_ZH.md)、[docs/G20_ZH.md](docs/G20_ZH.md)）。
> * **物理模型的严格上下界**：在一组精确有理积分算例上，通过 Krawczyk 区间算术严格认证出 **17,469 个互不相同的非奇异仿射根**（[verification/six_physical_lower.log](verification/six_physical_lower.log)）；同时从分块解数中扣除至少 **1,292 个边界根**（三虚轨道曲面至少 $`1{,}260`$ 个、配对态至少 $`32`$ 个），将物理上界压到 **12,557,300**（[docs/PHYSICAL_BOUNDARY_ZH.md](docs/PHYSICAL_BOUNDARY_ZH.md)）。
> * **仍待解决**：六轨道物理二体模型的精确解数（还需确定能量无穷远处六次与十次奇异谱集合的总交重数，并排除有限能量处的图边界）、非完全交区的正规性与 CM 性，以及 $`m \ge 7`$ 的具体整数值（[docs/RESULTANT.md](docs/RESULTANT.md) 给出了适用于任意 $`m`$ 的结式公式）。原文 [arXiv:2601.16646v3 第 5.3–5.4 节](https://arxiv.org/html/2601.16646v3) 用单值群方法算出了 $`11{,}920{,}113`$ 和 $`11{,}920{,}154`$ 两个数值结果（相差 $`41`$ 个），它们各自漏了多少根目前仍无法确定。

---

### 2. 一般自旋适配 CCS（任意 $`1 \le k < m`$，截断簇 $`\nu_2(\mathrm{Gr}(k,m))`$）

记 $`G = \mathrm{Gr}(k,m)`$，维数 $`d = k(m-k)`$，超平面类 $`H = c_1(\det S^*)`$。令 $`\Gamma \subset G \times \mathbb{P}^d`$ 为参考态仿射图 $`U = \binom{I}{X} \mapsto (U, [1:X])`$ 的图闭包， $`L`$ 为第二个射影因子的超平面类。对**任意** $`1 \le k < m`$，一般对称矩阵与物理二体模型下的精确 RCCS 解数分别等于：

```math
N_{\mathrm{sym}}(k,m) = \sum_{i=0}^{d} \int_{\Gamma} L^{d-i}(2H)^i, \qquad N_{\mathrm{phys}}(k,m) = \int_{\Gamma} c_d(TG \otimes \mathcal{O}(L)).
```

我们对 Grassmannian 上的退化秩层做逐级光滑吹起，再利用等变 Bott 局部化，把上面两个相交数都化成了只需有理数四则运算的显式有限和（实现代码见 [scripts/ccs_chern.py](scripts/ccs_chern.py)）：

| $`(k, m)`$ | 一般对称矩阵 ($`N_{\mathrm{sym}}`$) | 物理二体模型 ($`N_{\mathrm{phys}}`$) | 独立复核方式 |
| :---: | :---: | :---: | :--- |
| $`(1, m)`$（原文基线） | $`2^m - 1`$ | $`2^m - 1`$ | 还原 [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) 的结论（单电子对时两者相等） |
| **$`(2, 4)`$** | **$`61`$** | **$`41`$** | 两数均经 Julia 区间认证； $`N_{\mathrm{sym}}`$ 另由 Segre 类推前复核 |
| **$`(2, 5)`$** | **$`621`$** | **$`231`$** | 两数均经 Julia 区间认证； $`N_{\mathrm{sym}}`$ 另由 Segre 类推前复核 |
| **$`(2, 6)`$** | **$`6{,}997`$** | **$`1{,}245`$** | 两数均经 Julia 区间认证； $`N_{\mathrm{sym}}`$ 另由 Segre 类推前复核 |
| **$`(2, 7)`$** | **$`84{,}213`$** | **$`6{,}371`$** | 局部化公式精确求值（`ccs_chern.py`）； $`N_{\mathrm{sym}}`$ 另由 `ccs_dense.py` 复核 |
| **$`(3, 6)`$** | **$`41{,}983`$** | **$`3{,}483`$** | 物理数 $`3{,}483`$ 经 Julia 区间认证；对称数 $`41{,}983`$ 来自精确求和 |
| **$`(3, 7)`$** | **$`3{,}704{,}387`$** | **$`47{,}979`$** | 局部化公式精确求值（`ccs_chern.py`） |

当 $`k = 1`$ 时两类模型的解数完全相同；**只要电子对数 $`k \ge 2`$，物理二体模型的解数就立刻严格小于一般对称矩阵**（例如 $`41 < 61`$、 $`231 < 621`$、 $`1{,}245 < 6{,}997`$）。

---

## 三、证明思路概览

### 第 1 步：四、五轨道的完全交与正规性（[docs/CCD_ZH.md](docs/CCD_ZH.md)）

记占据轨道对偶空间为 $`U = (\mathbb{C}^2)^*`$，虚轨道空间为 $`W = \mathbb{C}^{m-2}`$。对 Price–Stelzer–Sverrisdóttir 激发环做 Cauchy 分解，可以得到

```math
R_2 = (\mathrm{Sym}^2 U \otimes \mathrm{Sym}^2 W) \oplus (\det U \otimes \wedge^2 W), \qquad R_4 = (\det U)^2 \otimes S_{22} W,
```

其中四激发二次映射 $`Q(t)`$ 正是 $`t^2 / 2`$ 投影到 $`R_4`$ 上的分量。

* **四轨道（$`m = 4`$）**： $`Q`$ 是 10 维空间上的单个满秩二次型（行列式为 $`3 / 65536`$），所以截断簇就是次数为 2 的光滑二次超曲面。
* **五轨道（$`m = 5`$）**：四激发对偶空间 $`R_4^* \cong \mathrm{Sym}^2(\wedge^2 \mathbb{C}^3)`$ 在 $`\mathrm{GL}_3(\mathbb{C})`$ 作用下只有 **3 条非零轨道**（对应三阶对称矩阵的秩 $`1, 2, 3`$，射影维数分别为 $`2, 4, 5`$）。它们在 21 维双激发空间上诱导出的二次型秩恰好是 **$`10, 14, 21`$**（已在 [lean/SpinRanks.lean](lean/SpinRanks.lean) 中用 Lean 4 认证）。据此立得雅可比降秩集维数不超过 $`\max(2+11, 4+7, 5+0) = 13`$，于是零纤维 $`Q^{-1}(0)`$ 每一支都恰好是 15 维；六个方程构成正则序列，结合 Serre 判据 $`R_1 + S_2`$ 证得正规且不可约；齐次化后无穷远边界至多 $`15 + 6 - 1 = 20 < 21`$ 维，藏不下多余分支，从而证明 $`V_{\{2\}}^{\mathrm{SU}(2)}`$ 是次数为 **64** 的正规 Cohen–Macaulay 素完全交。

### 第 2 步：为什么六轨道（$`m = 6`$）就已经不再是完全交？（[docs/CCD_ZH.md](docs/CCD_ZH.md)、[docs/PROOF_BOUNDARY_ZH.md](docs/PROOF_BOUNDARY_ZH.md)）

* **七轨道及以上（$`m \ge 7`$）**：只涉及第一个占据轨道的双激发子空间 $`L_1 = \mathrm{span}\{X_{1,b} X_{1,c}\}`$ 受泡利不相容原理限制，恒满足 $`T_2^2 = 0`$（已在 [lean/Excitation.lean](lean/Excitation.lean) 证明）。它在无穷远超平面 $`u = 0`$ 上张出一个维数为 $`\binom{m-1}{2} + N(m-1,3) - 1`$ 的线性锥；从 $`m = 7`$ 起该维数严格超过截断簇维数 $`D(m)`$（已在 [lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean) 对所有 $`m \ge 7`$ 证明），直接排除完全交。
* **六轨道（$`m = 6`$）的转折**：单靠 $`L_1`$ 只能得到 29 维锥（小于 36 维），并不足以否定完全交。但我们在四维虚轨道空间 $`W = \mathbb{C}^4`$ 中找到了更大的零纤维族——任取一个三维虚轨道子空间 $`W' \subset W`$，它内部都完整嵌入了一份五轨道问题，自带 15 维零纤维。由于一般张量可以由单指标缩并唯一反推出它所在的最小虚轨道子空间 $`W'`$，让 $`W'`$ 在 $`\mathbb{P}^3`$ 中自由变化，就能拼出一个 **$`15 + 3 = 18`$ 维的大家族**。它在无穷远超平面 $`u = 0`$ 上留下至少 $`18 + 20 - 1 = \mathbf{37} > 36`$ 维的多余集合。另一方面，由极化恒等式可知 $`Q`$ 的像张满 $`R_4`$，说明截断簇理想不含一次方程（$`I_1 = 0`$），却已经包含 $`s`$ 个线性无关的二次方程：如果它是高度 $`s`$ 的完全交，最小生成元就只能由这 $`s`$ 个二次方程张成，与 37 维无穷远边界矛盾，由此彻底否定了 $`m = 6`$ 的完全交性。

### 第 3 步：揭开五轨道“消失 26 解”的几何秘密（[docs/CCD_ZH.md](docs/CCD_ZH.md)）

把能量参数紧化到射影直线 $`[e : t] \in \mathbb{P}^1`$，线性矩阵束 $`[eI - tA, -tB]`$ 的核给出一个秩 6、次数 $`-22`$ 的向量丛 $`K \subset \mathcal{O}_{\mathbb{P}^1}^{28}`$：

* **一般对称矩阵（$`H_{04} \ne 0`$）**：二次图的多重次数 $`g_i = 2^{\min(i,6)}`$ 求和即得 **1,087**。
* **仅设 $`H_{04} = 0`$**：六个方程统一约去 $`t^2`$ 后，成为全局生成线丛 $`\mathcal{O}_{\mathbb{P}(K)}(2H - 2f)`$ 的六个截面，总相交数恰好为 $`64 \times (22 - 6) = \mathbf{1{,}024}`$。
* **物理二体模型**：参考态能量行 $`\ell`$ 与耦合块 $`C = H_{24}`$ 来自**同一个**二体降激发算符。对配对虚轨道态 $`y = v(w)`$ （构成 $`\mathbb{P}^5`$ 内的 Veronese 曲面 $`\nu_2(\mathbb{P}^2)`$），这一结构强制满足精确恒等式 $`Q(Cy) = \frac{1}{2}(\ell Cy)y`$（[scripts/check_geometry.py](scripts/check_geometry.py) 已逐项验证）。因此平面二次曲线 $`\{\ell C v(w) = 0\}`$ 经 Veronese 嵌入后，会在能量无穷远（$`t = 0`$）处留下一条**光滑有理四次曲线 $`T`$**，落入六个方程的公共零点中。
* 沿曲线 $`T`$，六个方程对应线丛的总一阶陈数为 $`6 \times 8 = 48`$，曲线的法丛次数为 $`6 \times 4 - 2 = 22`$，且 [scripts/conic.py](scripts/conic.py) 在模 101 有限域上证明沿整条曲线 $`6 \times 7`$ 雅可比矩阵处处保持满秩 5（无额外退化的干净过剩相交）。代入 Fulton 过剩相交公式，立刻得到孤立仿射根至多 $`1{,}024 - (48 - 22) = \mathbf{998}`$ 个；在同一组精确二进有理算例上，Julia 区间算术认证出 **998 个互不相同的非奇异根**，上下界严丝合缝锁定 **998**。

### 第 4 步：攻克六轨道非完全交次数 722,024 与物理上下界（[docs/SIX_FIBER_ZH.md](docs/SIX_FIBER_ZH.md)、[docs/G20_ZH.md](docs/G20_ZH.md)、[docs/PHYSICAL_BOUNDARY_ZH.md](docs/PHYSICAL_BOUNDARY_ZH.md)）

* **五分支零纤维与第 19 个多重次数**：仿射零纤维 $`Q^{-1}(0) \subset \mathbb{C}^{36}`$ 恰好分解为 **五个不可约分支**，维数依次为 $`18, 18, 18, 16, 16`$。三支最高维分支的约化射影次数分别是 **$`6{,}752`$**（超平面分支，一般点重数为 2）、**$`400`$**（I 支）和 **$`28{,}464`$**（II 支，通过局部转置与等变局部化在 [docs/SIX_DEGREE_II_ZH.md](docs/SIX_DEGREE_II_ZH.md) 中算出）。由此直接得到首个出现亏格的多重次数：

  ```math
  g_{19} = 2^{19} - 2 \cdot 6{,}752 - 400 - 28{,}464 = 481{,}920.
  ```

* **精确算出射影次数 $`g_{20} = \deg V = 722{,}024`$**：在一般 20 维切片上，无穷远基集合是一条总次数 $`d = 2 \cdot 6{,}752 + 400 + 28{,}464 = 42{,}368`$、算术亏格 $`239{,}221`$ 的射影曲线（在 [docs/G20_ZH.md](docs/G20_ZH.md) 中通过法丛、双覆盖分歧和伴随公式算出）。代入吹起公式即得 $`b = g_{20} = \mathbf{722{,}024}`$，进而直接锁死一般对称解数 $`1{,}006{,}207 + 17 b = \mathbf{13{,}280{,}615}`$ 以及仅设 $`H_{04} = 0`$ 的分块解数 $`1{,}006{,}208 + 16 b = \mathbf{12{,}558{,}592}`$。
* **物理模型的上下界**：在一般物理模型中，能量无穷远处的根必然导致一个六阶算符出现零特征值（六次方程），或者有三个特征值之和为零（十次方程）。三虚轨道支撑上切出的四组边界解（$`640 + 272 + 272 + 76 = 1{,}260`$）与配对态上的 $`32`$ 个解在统一的小扰动下彼此分离，至少扣掉 $`1{,}292`$ 个解，给出上界 $`N_{\mathrm{phys}} \le \mathbf{12{,}557{,}300}`$；与此同时，在一组精确有理积分上追踪 $`32{,}768`$ 条路径并对终点及其复共轭做联合 Krawczyk 区间认证，得到严格下界 $`N_{\mathrm{phys}} \ge \mathbf{17{,}469}`$。

### 第 5 步：一般自旋适配 RCCS 的吹起与局部化（[docs/CCS_ZH.md](docs/CCS_ZH.md)）

对一般对称矩阵，把 $`H_{\mathrm{el}}\psi`$ 在参考态与单激发上的投影（次数类 $`2H`$）与直线 $`[1:X]`$ 匹配，即得多重次数和 $`N_{\mathrm{sym}}`$。对物理二体模型，做相似变换 $`e^{-T_1}He^{T_1}`$ 后，单激发方程化为双正交 Fock 方程 $`(-X, I)F(P)U = 0`$，并自然延拓为图闭包 $`\Gamma`$ 上扭曲切丛 $`TG \otimes \mathcal{O}(L)`$ 的全局截面。我们构造了两类显式的八重对称双电子积分（$`w^{\otimes 4}`$ 与 $`(aa^T)\otimes(bb^T) + (bb^T)\otimes(aa^T)`$），证明参数空间到 $`\Gamma`$ 上每一点（包括无穷远边界 $`u = 0`$ 和参考点 $`X = 0`$）的纤维都满射。最后对占据投影 $`(k-1)`$ 阶子式定义的基理想从高余秩到低余秩逐层光滑吹起，套用 Bott 不动点局部化公式，便得到 [scripts/ccs_chern.py](scripts/ccs_chern.py) 中的显式有理有限和。

---

## 四、验证分工与透明度说明

> **重要说明**：与姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures) 一样，本项目采用“**复代数几何书面证明 + Lean 4.19.0 机器认证有限证书 + Python / Julia 精确计算**”的混合验证方式，**并非**将高度定理、Serre 正规性、Fulton 过剩相交、吹起伴随公式或 Grassmannian 等变局部化端到端形式化进 Lean 4。全部研究结论**尚未经过独立同行评议**。

Lean 工程中的 **22 条公开定理**均在 `Lean 4.19.0` + `mathlib v4.19.0` 下通过 `lake --wfail build`（零警告、零 `sorry`），仅依赖三个标准公理（`propext`、`Classical.choice`、`Quot.sound`）。

| 验证层级 | 核验内容 | 对应文件 |
| :--- | :--- | :--- |
| **Lean 4.19.0**（22 条公理审计定理） | PSS 三次商环中单占据三次项及 $`L_1`$ 双激发平方为零；自然数二项式形式下所有 $`m \ge 7`$ 的严格维数不等式；6 个关键有理矩阵精确秩（$`m=4,5,6`$）；能量束伴随恒等式、21 次首项系数与五轨道过剩算术（`998`）；六轨道二平面行列式变换、五参数秩三截面恒等式、三次因式和零阻碍、三阶标量矩阵秩阻碍，以及六轨道最终次数与边界算术（`722,024`、`13,280,615`、`12,558,592`、`12,557,300`） | [lean/Excitation.lean](lean/Excitation.lean)、[lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean)、[lean/SpinRanks.lean](lean/SpinRanks.lean)、[lean/SixOrbital.lean](lean/SixOrbital.lean)、[lean/Cofactor.lean](lean/Cofactor.lean)、[lean/AxiomAudit.lean](lean/AxiomAudit.lean) |
| **Python 精确代数**（SymPy / python-flint） | 费米 CAR 符号、Gram 投影与 Fock/PSS 乘法表逐项核对；四轨道单变量消元（`21 / 20 / 20`）；五轨道降激发极化恒等式及模 101 曲线满秩/可控性检验；六轨道五个 Macaulay 切片秩、各分支雅可比与横向二次阻碍、基曲线证书、II 支局部化（`28,464`）、物理矩阵束判别式及边界切片；RCCS 精确局部化与 Segre 求和 | [scripts/fock.py](scripts/fock.py)、[scripts/m4_elimination.py](scripts/m4_elimination.py)、[scripts/check_geometry.py](scripts/check_geometry.py)、[scripts/conic.py](scripts/conic.py)、[scripts/six_fiber.py](scripts/six_fiber.py)、[scripts/six_partial_transpose.py](scripts/six_partial_transpose.py)、[scripts/g20.py](scripts/g20.py)、[scripts/physical_boundary.py](scripts/physical_boundary.py)、[scripts/lowering_spectrum.py](scripts/lowering_spectrum.py)、[scripts/ccs_chern.py](scripts/ccs_chern.py) |
| **Julia 区间算术**（`HomotopyContinuation.jl`） | 在精确有理算例上用 Krawczyk 区间算术严格认证互不相同的非奇异解个数下界：$`m=4`$（`20`、`20`）、$`m=5`$（`1,024`、`998`）、$`m=6`$（物理下界 **17,469** 个根）及 RCCS `(2,4)`、`(2,5)`、`(2,6)`、`(3,6)` | [experiments/lifted.jl](experiments/lifted.jl)、[experiments/m6_physical_lower.jl](experiments/m6_physical_lower.jl)、[experiments/ccs_physical.jl](experiments/ccs_physical.jl)、[experiments/ccs_dense.jl](experiments/ccs_dense.jl) |
| **书面代数几何证明** | $`\mathrm{GL}_3`$ 轨道分类、高度定理 / 正则序列 / Serre $`R_1+S_2`$ 正规性、六轨道五分支分类、两次吹起、基曲线正则嵌入 / 双覆盖分歧与伴随公式、Birkhoff–Grothendieck 全局生成与 Fulton 过剩相交（`48 - 22 = 26`）、六轨道物理边界扰动、任意尺寸结式公式、Grassmannian 逐层余秩吹起与 Bott 局部化 | [docs/CCD_ZH.md](docs/CCD_ZH.md)、[docs/SIX_FIBER_ZH.md](docs/SIX_FIBER_ZH.md)、[docs/SIX_DEGREE_II_ZH.md](docs/SIX_DEGREE_II_ZH.md)、[docs/G20_ZH.md](docs/G20_ZH.md)、[docs/PHYSICAL_BOUNDARY_ZH.md](docs/PHYSICAL_BOUNDARY_ZH.md)、[docs/CCS_ZH.md](docs/CCS_ZH.md)、[docs/PROOF_BOUNDARY_ZH.md](docs/PROOF_BOUNDARY_ZH.md)、[docs/RESULTANT.md](docs/RESULTANT.md) |

核验日志：[Python 核验日志 (`verification/python.log`)](verification/python.log) · [Lean 核验日志 (`verification/lean.log`)](verification/lean.log) · [六轨道区间认证日志 (`verification/six_physical_lower.log`)](verification/six_physical_lower.log) · [含 Julia 的历史全流程日志 (`verification/reproduce.log`)](verification/reproduce.log)

---

## 五、目录结构与一键复现

```text
.
├── README.md / README_ZH.md          # 中英文项目主页
├── RELEASE_NOTES.md                  # 六轨道 RCCD 新成果双语发布说明
├── LICENSE / NOTICE.md               # MIT 许可证、第三方文献归属与 AI 辅助声明
├── reproduce.py                      # 一键复现入口（串联 Python / Julia / Lean）
├── requirements.txt                  # Python 依赖（SymPy、NumPy、python-flint）
├── Project.toml / Manifest.toml      # 锁定的 Julia 1.11 依赖（HomotopyContinuation 2.24.1）
├── docs/
│   ├── CCD_ZH.md / CCD.md            # 四电子 RCCD 完全交判定与 m=4,5 解数证明
│   ├── SIX_FIBER_ZH.md / .md         # 六轨道五分支零纤维分类与 g_19 计算
│   ├── SIX_DEGREE_II_ZH.md / .md     # II 支精确次数 28,464 的交数计算
│   ├── G20_ZH.md / G20.md            # 由无穷远基曲线亏格算得射影次数 722,024
│   ├── PHYSICAL_BOUNDARY_ZH.md / .md # 六轨道物理边界的谱判据与上下界证明
│   ├── CCS_ZH.md / CCS.md            # 一般 (k,m) RCCS 证明与有限局部化公式
│   ├── PROOF_BOUNDARY_ZH.md / .md    # 大轨道（m ≥ 7）边界分析与极小生成元证明
│   ├── RESULTANT.md                  # 任意尺寸非完全交范围的有限结式公式
│   └── SOURCE_AUDIT.md               # 锁定版本的 arXiv 文献核对（含 SHA-256 与公式锚点）
├── lean/                             # 自包含 Lean 4.19.0 + mathlib v4.19.0 形式化工程
│   ├── Excitation.lean               # PSS 三次商环与单占据子空间平方为零
│   ├── SpinAdaptedCC.lean            # Narayana 维数不等式与过剩相交算术
│   ├── SpinRanks.lean                # 有理矩阵精确秩的分裂分解证书
│   ├── SixOrbital.lean               # 二平面行列式、秩三截面恒等式与六轨道算术
│   ├── Cofactor.lean                 # 能量束伴随核向量与 21 次首项系数
│   └── AxiomAudit.lean               # 覆盖全部 22 条公开定理的公理审计入口
├── scripts/                          # Python 精确代数与有限域证书脚本
├── experiments/                      # Julia HomotopyContinuation 区间认证脚本
└── verification/                     # 已归档 Python、Lean 与 Julia 核验日志
```

**一键复现**（需安装 Python 3.10+、Julia 1.11 与 Lean 4.19.0 的 `lake`；首次运行需联网获取 mathlib 缓存与 Julia 依赖）：

```powershell
python -m pip install -r requirements.txt
python reproduce.py
```

也可以按需单独运行某一环节：

```powershell
python reproduce.py --only python              # 运行全部 10 项 Python (SymPy / FLINT) 精确证书
python reproduce.py --only julia               # 运行四/五轨道及 RCCS 的 Julia Krawczyk 区间认证
python reproduce.py --only six-physical-lower  # 单独复现六轨道 32,768 条路径与 17,469 根区间认证
python reproduce.py --only lean                # 编译 Lean 4.19 工程并审计全部 22 条公开定理
```

注：`experiments/lifted.jl` 利用抬升四激发坐标与双齐次分组，五轨道完整稠密启动仅需追踪 `1,408` 条路径。

---

[MIT 许可证](LICENSE) · [第三方归属与 AI 辅助声明 (`NOTICE.md`)](NOTICE.md)
