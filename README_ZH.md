# 自旋适配耦合簇的代数几何：完全交临界点、六轨道精确次数与一般 CC Degree

> **回应 Faulstich–Sverrisdóttir（[arXiv:2601.16646v3](https://arxiv.org/abs/2601.16646v3)，*Algebraic Geometry for Spin-Adapted Coupled Cluster Theory*）留下的核心理论空白**：完整确定四电子自旋适配 CCD 截断簇何时构成完全交（仅在 $m = 4, 5$ 成立，到 $m = 6$ 即已失效）；严格推导出五轨道物理 RCCD 解数 **998** 背后的无穷远有理四次曲线；进一步攻克非完全交的**六轨道截断簇射影次数 `722,024`**、**稠密对称解数 `13,280,615`**、**$H_{04}=0$ 分块解数 `12,558,592`**，并给出物理二体解数的严格认证区间 **`17,469` 至 `12,557,300`**；同时对任意 $1 \le k < m$ 给出自旋适配 CCS（$\nu_2(\mathrm{Gr}(k,m))$）的双口径精确求和公式。

**耦合簇代数几何三部曲**：
[无自旋四电子 CCD（FGNP，arXiv:2602.16580v2）](https://github.com/CXY-one/four-electron-ccd-conjectures) · [Grassmannian 图理想（BSS，arXiv:2310.15474）](https://github.com/CXY-one/bss-conjecture-14) · **自旋适配 RCCD 与 RCCS（本仓库）**

[English Main Guide (`README.md`)](README.md) · [六轨道新成果发布说明 (`RELEASE_NOTES.md`)](RELEASE_NOTES.md) · [四电子 RCCD 证明 (`docs/CCD_ZH.md`)](docs/CCD_ZH.md) · [六轨道五分支分类 (`docs/SIX_FIBER_ZH.md`)](docs/SIX_FIBER_ZH.md) · [六轨道次数 `722,024` (`docs/G20_ZH.md`)](docs/G20_ZH.md) · [六轨道物理边界 (`docs/PHYSICAL_BOUNDARY_ZH.md`)](docs/PHYSICAL_BOUNDARY_ZH.md) · [一般 RCCS 证明 (`docs/CCS_ZH.md`)](docs/CCS_ZH.md) · [文献核对 (`docs/SOURCE_AUDIT.md`)](docs/SOURCE_AUDIT.md)

---

## 一、这项工作要解决什么问题？

在量子化学计算中，闭壳层分子通常采用**自旋适配（$\mathrm{SU}(2)$ 单态）**耦合簇方法（RCCS / RCCD），而不是维度大得多的无自旋轨道形式。Faulstich 与 Sverrisdóttir 在 [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) 中（结合 Price–Stelzer–Sverrisdóttir [arXiv:2601.06295](https://arxiv.org/abs/2601.06295) 的激发环构造），把单态多电子空间刻画为维数等于 Narayana 数 $N(m+1,k+1)$ 的交换 Artinian 环，将同伦求解需要追踪的路径数压缩了数个量级。

不过，原文在代数几何层面留下了三个核心悬念：

1. **四电子自旋适配 CCD（$k = 2$）何时是完全交？六轨道（全电子 $\mathrm{LiH}$ / 冻核 $\mathrm{H_2O}$）的精确次数是多少？** 在无自旋四电子 CCD 中，完全交性质一直保持到了 $n = 12$ 个自旋轨道（见姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures)）。换到自旋适配截断簇 $V_{\{2\}}^{\mathrm{SU}(2)}$ 后，对应 $n = 12$ 自旋轨道的 **$m = 6$ 空间轨道还能保持完全交吗？它的精确射影次数和解数到底是多少？**
2. **原文表 1 中的 `20` 和 `998` 究竟是怎么来的？** 如果用一般稠密对称矩阵来算，$m = 4, 5$ 的复数解个数分别是 **21** 和 **1,087**；即便按照 Slater–Condon 规则令参考态与四激发的耦合块 $H_{04} = 0$，$m = 5$ 依然有 **1,024** 个解。**换回真实物理二体哈密顿量时，少掉的那 26 个解到底去了哪里？**
3. **多电子对（$k \ge 2$）自旋适配 CCS 的精确解数是多少？** 原文已经证明单激发截断簇是 Grassmannian 的二次 Veronese 嵌入 $V_{\{1\}}^{\mathrm{SU}(2)} \cong \nu_2(\mathrm{Gr}(k,m))$，但精确 CC degree 只证到了单个电子对（$k = 1$）的 $2^m - 1$，对所有 $k \ge 2$ 尚属空白。

---

## 二、核心结论一览

### 第一部分：四电子自旋适配 CCD（$k = 2$，空间轨道数 $m \ge 4$）

在由参考态、双激发与四激发张成的射影空间 $\mathbb{P}(\mathbb{C} \oplus R_2 \oplus R_4)$ 中，双激发振幅有 $D = (m-2)(2m-3)$ 个，四激发给出 $s = N(m-1,3) = \frac{(m-1)(m-2)^2(m-3)}{12}$ 个二次方程。我们证明：

> **四电子自旋适配 CCD 截断簇 $V_{\{2\}}^{\mathrm{SU}(2)}$ 是完全交（概形意义下），当且仅当空间轨道数 $m = 4$ 或 $5$。**

无论轨道数 $m \ge 4$ 取多大，截断簇的齐次素理想都是饱和理想 $(u y - Q(t)) : u^\infty$。当 $m = 4$ 或 $5$ 时，这 $s$ 个二次方程本身就生成该素理想，且齐次坐标环既是正规环也是 Cohen–Macaulay 环。与无自旋四电子 CCD 不同，**自旋适配情形在 $m = 6$（$n = 12$ 自旋轨道）就已打破完全交**——但通过对六轨道零纤维的五个不可约分支做完整分类，并算清无穷远基曲线的次数与算术亏格，我们依然精确求出了六轨道的截断簇射影次数（**722,024**）、一般稠密对称解数（**13,280,615**）以及仅设 $H_{04}=0$ 的一般分块解数（**12,558,592**）。

下表统计固定参考态仿射图上的一般孤立复数解个数；“物理二体”口径指将满足标准对称性的独立单电子积分 $h_{pq}$ 与八重对称空间双电子积分 $v_{pqrs}$ 推广到复数域（即一般物理二体电子哈密顿量）：

| 空间轨道数 $m$ | 双激发 $D$ / 四激发 $s$ | 仿射零纤维维数 $\dim Q^{-1}(0)$ | 截断簇射影次数 | 稠密对称矩阵 | 仅设 $H_{04}=0$ | 物理二体哈密顿量 | 是否为完全交 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **$4$**（$n=8$） | $10 / 1$ | $9$（不可约） | **$2$** | **$21$** | **$20$** | **$20$** | **是**（光滑二次超曲面、正规、CM） |
| **$5$**（$n=10$） | $21 / 6$ | $15$（不可约） | **$64$** | **$1{,}087$** | **$1{,}024$** | **$998$** | **是**（素完全交、正规、CM） |
| **$6$**（$n=12$） | $36 / 20$ | **$18$**（五支） | **$722{,}024$** | **$13{,}280{,}615$** | **$12{,}558{,}592$** | **$17{,}469$ 至 $12{,}557{,}300$** | **否**（五分支零纤维） |
| **$\ge 7$**（$n \ge 14$） | $D(m) / s(m)$ | $\ge \binom{m-1}{2}$ | 尚未确定 | 尚未确定 | 尚未确定 | 尚未确定 | **否**（单占据子空间 $L_1$ 导致无穷远出现多余分支） |

> **六轨道（$m = 6$）最新进展与尚存开放问题（详见 [RELEASE_NOTES.md](RELEASE_NOTES.md)）**：
> * **已精确解决**：完整分类出仿射零纤维的五个不可约分支（维数 $18, 18, 18, 16, 16$），算得缺损多重次数 $g_{19} = 481{,}920$、射影次数 $b = g_{20} = \deg V = \mathbf{722{,}024}$，并由此精确确定一般稠密对称解数 $1{,}006{,}207 + 17 b = \mathbf{13{,}280{,}615}$ 与仅设 $H_{04}=0$ 分块解数 $1{,}006{,}208 + 16 b = \mathbf{12{,}558{,}592}$（见 [docs/SIX_FIBER_ZH.md](docs/SIX_FIBER_ZH.md)、[docs/SIX_DEGREE_II_ZH.md](docs/SIX_DEGREE_II_ZH.md)、[docs/G20_ZH.md](docs/G20_ZH.md)）。
> * **物理二体严格上下界**：在一组精确有理积分见证上，Krawczyk 区间算术认证了 **17,469 个互异非奇异仿射根**（[verification/six_physical_lower.log](verification/six_physical_lower.log)）；另一方面，从一般分块计数扣除至少 **1,292 个边界根**（三虚轨道曲面至少 $1{,}260$ 个、配对态至少 $32$ 个），将物理上界压至 **12,557,300**（[docs/PHYSICAL_BOUNDARY_ZH.md](docs/PHYSICAL_BOUNDARY_ZH.md)）。
> * **仍待解决**：六轨道物理二体模型的精确整数解数（取决于能量无穷远处六次与十次奇异谱集合的总交重数，以及有限能量处可能出现的图边界）、非完全交区的正规性与 CM 性质，以及 $m \ge 7$ 的具体数值求值（[docs/RESULTANT.md](docs/RESULTANT.md) 给出了任意 $m$ 的有限结式公式）。原文 [arXiv:2601.16646v3 第 5.3–5.4 节](https://arxiv.org/html/2601.16646v3) 的两次数值单值群求解分别得到 $11{,}920{,}113$ 和 $11{,}920{,}154$ 个解（相差 $41$ 个），各自遗漏多少根目前仍未知。

---

### 第二部分：一般自旋适配 CCS（$\nu_2(\mathrm{Gr}(k,m))$，任意 $1 \le k < m$）

记 $G = \mathrm{Gr}(k,m)$、$d = k(m-k)$、$H = c_1(\det S^*)$，$\Gamma \subset G \times \mathbb{P}^d$ 为参考态仿射图 $U = \binom{I}{X} \mapsto (U, [1:X])$ 的图闭包，$L$ 为第二个射影因子的超平面类。对**任意** $1 \le k < m$，稠密对称矩阵与物理二体积分（八重对称 ERI）两种口径下的精确 RCCS 解数分别由以下相交数给出：

$$
N_{\mathrm{sym}}(k,m) = \sum_{i=0}^{d} \int_{\Gamma} L^{d-i}(2H)^i, \qquad N_{\mathrm{phys}}(k,m) = \int_{\Gamma} c_d(TG \otimes \mathcal{O}(L)).
$$

通过对 Grassmannian 上的退化秩层逐级吹起并应用等变 Bott 局部化，两个相交数都化成了只需有理数四则运算的显式有限和（代码见 [scripts/ccs_chern.py](scripts/ccs_chern.py)）：

| $(k, m)$ | 稠密对称矩阵 ($N_{\mathrm{sym}}$) | 物理二体哈密顿量 ($N_{\mathrm{phys}}$) | 独立核验情况 |
| :---: | :---: | :---: | :--- |
| $(1, m)$（原文已知基线） | $2^m - 1$ | $2^m - 1$ | 与 [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) 一致（单电子对时两口径相等） |
| **$(2, 4)$** | **$61$** | **$41$** | 两数均通过 Julia 区间算术认证；$N_{\mathrm{sym}}$ 另由 Segre 类推前独立复核 |
| **$(2, 5)$** | **$621$** | **$231$** | 两数均通过 Julia 区间算术认证；$N_{\mathrm{sym}}$ 另由 Segre 类推前独立复核 |
| **$(2, 6)$** | **$6{,}997$** | **$1{,}245$** | 两数均通过 Julia 区间算术认证；$N_{\mathrm{sym}}$ 另由 Segre 类推前独立复核 |
| **$(2, 7)$** | **$84{,}213$** | **$6{,}371$** | 精确局部化公式求值（`ccs_chern.py`）；$N_{\mathrm{sym}}$ 另由 `ccs_dense.py` 复核 |
| **$(3, 6)$** | **$41{,}983$** | **$3{,}483$** | 物理数 $3{,}483$ 通过 Julia 区间认证；稠密数 $41{,}983$ 来自精确求和 |
| **$(3, 7)$** | **$3{,}704{,}387$** | **$47{,}979$** | 精确局部化公式求值（`ccs_chern.py`） |

可以看到，只有单个电子对（$k = 1$）时两种口径恰好重合；**从 $k = 2$ 起，物理二体哈密顿量的解数立刻严格小于一般稠密对称矩阵**（`41 < 61`、`231 < 621`、`1,245 < 6,997`）。

---

## 三、核心证明思路拆解

### 第 1 步：表示论分解与四、五轨道的完全交和正规性（[docs/CCD_ZH.md](docs/CCD_ZH.md)）

令 $U = (\mathbb{C}^2)^*$ 表示占据轨道对偶空间，$W = \mathbb{C}^{m-2}$ 表示虚轨道空间。对 Price–Stelzer–Sverrisdóttir 激发环作 Cauchy 分解，立得

$$
R_2 = (\mathrm{Sym}^2 U \otimes \mathrm{Sym}^2 W) \oplus (\det U \otimes \wedge^2 W), \qquad R_4 = (\det U)^2 \otimes S_{22} W,
$$

其中四激发二次映射 $Q(t)$ 正是 $t^2 / 2$ 向 $R_4$ 的投影。

* **四轨道（$m = 4$）**：$Q$ 是 10 维空间上的单个满秩二次型（行列式为 $3 / 65536$），因此截断簇是次数为 $2$ 的光滑二次超曲面。
* **五轨道（$m = 5$）**：四激发对偶空间 $R_4^* \cong \mathrm{Sym}^2(\wedge^2 \mathbb{C}^3)$ 在 $\mathrm{GL}_3(\mathbb{C})$ 作用下仅有 **3 条非零轨道**（对应三阶对称矩阵的秩 $1, 2, 3$，射影维数分别为 $2, 4, 5$）。这三条轨道在 21 维振幅空间上诱导出的二次型精确秩分别为 **$10, 14, 21$**（均已在 [lean/SpinRanks.lean](lean/SpinRanks.lean) 中经 Lean 4 认证）。由此立得雅可比矩阵降秩集的维数不超过 $\max(2+11, 4+7, 5+0) = 13$，从而零纤维 $Q^{-1}(0)$ 每一支都恰好是 15 维；六个方程构成正则序列，结合 Serre 判据 $R_1 + S_2$ 证得其正规且不可约；齐次化后无穷远边界维数至多 $15 + 6 - 1 = 20 < 21$，容不下多余分支，故 $V_{\{2\}}^{\mathrm{SU}(2)}$ 是次数为 **64** 的正规 Cohen–Macaulay 素完全交。

### 第 2 步：为什么到六轨道（$m = 6$）就已经不是完全交？（[docs/CCD_ZH.md](docs/CCD_ZH.md)、[docs/PROOF_BOUNDARY_ZH.md](docs/PROOF_BOUNDARY_ZH.md)）

* **七轨道及以上（$m \ge 7$）**：只涉及第一个占据轨道的双激发子空间 $L_1 = \mathrm{span}\{X_{1,b} X_{1,c}\}$ 受泡利不相容原理限制，恒有 $T_2^2 = 0$（已在 [lean/Excitation.lean](lean/Excitation.lean) 证明）。它在无穷远超平面 $u = 0$ 上张出一个维数为 $\binom{m-1}{2} + N(m-1,3) - 1$ 的线性锥；从 $m = 7$ 起该维数严格大于截断簇维数 $D(m)$（已在 [lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean) 对所有 $m \ge 7$ 证明），直接排除完全交。
* **六轨道（$m = 6$）的意外转折**：单靠 $L_1$ 只能给出 29 维锥（小于 36 维），挡不住完全交；但我们发现了一个更大的零纤维族——在四维虚轨道空间 $W = \mathbb{C}^4$ 中，任意选定一个三维子空间 $W' \subset W$，其内部都完整嵌入了一份五轨道问题，自带一个 15 维零纤维。由于一般张量可以由单指标缩并唯一反推出它所在的最小虚轨道子空间 $W'$，当 $W'$ 在三维射影空间 $\mathbb{P}^3$ 中自由变化时，这些 15 维零纤维便拼出一个 **$15 + 3 = 18$ 维的大家族**。它在无穷远超平面 $u = 0$ 上产生至少 $18 + 20 - 1 = \mathbf{37} > 36$ 维的集合。再结合极化恒等式说明 $Q$ 的像张满 $R_4$，截断簇理想不含一次方程（$I_1 = 0$）却已包含 $s$ 个线性无关二次型：若该理想为高度 $s$ 的完全交，这 $s$ 个二次型就必须张成它的全部最小生成元，与 37 维无穷远边界矛盾，从而彻底排除了 $m = 6$ 为完全交的可能。

### 第 3 步：五轨道“消失 26 解”的几何真相：$1{,}087 \to 1{,}024 \to 998$（[docs/CCD_ZH.md](docs/CCD_ZH.md)）

把能量参数紧化到射影直线 $[e : t] \in \mathbb{P}^1$，线性矩阵束 $[eI - tA, -tB]$ 的核给出秩 6、次数 $-22$ 的向量丛 $K \subset \mathcal{O}_{\mathbb{P}^1}^{28}$：

* **一般稠密对称矩阵（$H_{04} \ne 0$）**：二次图的多重次数 $g_i = 2^{\min(i,6)}$ 求和即得 **1,087**。
* **仅设 $H_{04} = 0$**：六个方程可以统一约去 $t^2$，化为全局生成线丛 $\mathcal{O}_{\mathbb{P}(K)}(2H - 2f)$ 的六个截面，总相交数恰好为 $64 \times (22 - 6) = \mathbf{1{,}024}$。
* **真实物理二体哈密顿量**：参考态能量行 $\ell$ 与耦合块 $C = H_{24}$ 源自**同一个**二体降激发算符。对于配对虚轨道态 $y = v(w)$（$\mathbb{P}^5$ 内的 Veronese 曲面 $\nu_2(\mathbb{P}^2)$），这一结构强制满足精确恒等式 $Q(Cy) = \frac{1}{2}(\ell Cy)y$（[scripts/check_geometry.py](scripts/check_geometry.py) 已逐项验算）。于是平面二次曲线 $\{\ell C v(w) = 0\}$ 经 Veronese 映射变成一条**光滑有理四次曲线 $T$**，必然落在能量无穷远（$t = 0$）处六个方程的公共零点中。
* 沿曲线 $T$，六个方程对应线丛的总一阶陈数为 $6 \times 8 = 48$，法丛次数为 $6 \times 4 - 2 = 22$，且 [scripts/conic.py](scripts/conic.py) 模 101 验证沿整条曲线 $6 \times 7$ 雅可比矩阵处处满秩 5（无额外退化的干净过剩相交）。由 Fulton 过剩相交公式立得仿射孤立根至多 $1{,}024 - (48 - 22) = \mathbf{998}$ 个；同一精确二进有理算例上，Julia 区间算术认证出 **998 个互异非奇异根**，上下界精确夹死 **998**。

### 第 4 步：攻克六轨道非完全交次数 `722,024` 与物理上下界（[docs/SIX_FIBER_ZH.md](docs/SIX_FIBER_ZH.md)、[docs/G20_ZH.md](docs/G20_ZH.md)、[docs/PHYSICAL_BOUNDARY_ZH.md](docs/PHYSICAL_BOUNDARY_ZH.md)）

* **五分支零纤维分类与第 19 个多重次数**：仿射零纤维 $Q^{-1}(0) \subset \mathbb{C}^{36}$ 恰好分解为**五个不可约分支**，维数依次为 $18, 18, 18, 16, 16$。三支最高维分支的约化射影次数分别为 **$6{,}752$**（超平面分支，一般点重数为 2）、**$400$**（I 支）与 **$28{,}464$**（II 支，通过局部转置与等变局部化在 [docs/SIX_DEGREE_II_ZH.md](docs/SIX_DEGREE_II_ZH.md) 中算出）。由此直接得到首个缺损多重次数：
  $$
  g_{19} = 2^{19} - 2 \cdot 6{,}752 - 400 - 28{,}464 = 481{,}920.
  $$
* **精算射影次数 $g_{20} = \deg V = 722{,}024$**：在一般 20 维切片上，无穷远基集合是一条总次数 $d = 2 \cdot 6{,}752 + 400 + 28{,}464 = 42{,}368$、算术亏格 $239{,}221$ 的射影曲线（由带状法丛、双覆盖分歧与伴随公式在 [docs/G20_ZH.md](docs/G20_ZH.md) 中求得）。代入吹起公式立即得出 $b = g_{20} = \mathbf{722{,}024}$，进而锁死一般稠密对称解数 $1{,}006{,}207 + 17 b = \mathbf{13{,}280{,}615}$ 与仅设 $H_{04}=0$ 的一般分块解数 $1{,}006{,}208 + 16 b = \mathbf{12{,}558{,}592}$。
* **物理二体边界与区间下界**：在一般物理模型中，能量无穷远处的根必然导致一个六阶算符出现零特征值（六次方程）或三个特征值之和为零（十次方程）。三虚轨道支撑上的四组切片（$640 + 272 + 272 + 76 = 1{,}260$）与配对态上的 $32$ 个根在同一族扰动中彼此分离，至少扣除 $1{,}292$ 个边界根，给出上界 $N_{\mathrm{phys}} \le \mathbf{12{,}557{,}300}$；同时，在一组精确有理积分上追踪 $32{,}768$ 条路径并对终点及其复共轭联合做 Krawczyk 区间认证，得到严格下界 $N_{\mathrm{phys}} \ge \mathbf{17{,}469}$。

### 第 5 步：任意 $(k, m)$ 自旋适配 RCCS 的吹起与局部化（[docs/CCS_ZH.md](docs/CCS_ZH.md)）

一般稠密对称矩阵对应图闭包 $\Gamma$ 上 $2H$ 与 $L$ 的加权多重次数之和；而物理二体情形下，经相似变换 $e^{-T_1}He^{T_1}$ 后，单激发方程化为双正交 Fock 残差 $(-X, I)F(P)U = 0$，自然延拓为 $\Gamma$ 上扭曲切丛 $TG \otimes \mathcal{O}(L)$ 的全局截面。通过构造两类显式的八重对称双电子积分（$w^{\otimes 4}$ 与 $(aa^T)\otimes(bb^T) + (bb^T)\otimes(aa^T)$），我们证明参数族在图闭包 $\Gamma$ 的每一点（包括无穷远边界 $u = 0$ 和参考点 $X = 0$）都满射到对应纤维。最后，对占据投影 $(k-1)$ 阶子式定义的基理想从高余秩向低余秩逐层光滑吹起，套用 Bott 不动点局部化公式，便得到 [scripts/ccs_chern.py](scripts/ccs_chern.py) 中的显式有理有限和。

---

## 四、不同层级的验证分工（Lean 4 vs. 数值/符号脚本 vs. 书面证明）

> **透明度说明**：与姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures) 一致，本项目采用**“高阶复代数几何书面证明 + Lean 4.19.0 机器认证有限证书 + Python / Julia 精确认证”**的混合验证路线，**并非**将高度定理、Serre 正规性、Fulton 过剩相交公式、吹起伴随公式或 Grassmannian 等变局部化端到端形式化进 Lean 4。所有研究结果**尚未经过独立同行评议**。

Lean 工程中的 **22 项公开定理**均在 `Lean 4.19.0` + `mathlib v4.19.0` 下以 `lake --wfail build` 零警告、零 `sorry` 通过编译，仅依赖三个标准公理（`propext`、`Classical.choice`、`Quot.sound`）。

| 验证层级 | 承担的核验内容 | 关键文件 |
| :--- | :--- | :--- |
| **Lean 4.19.0**（22 条公理审计定理） | PSS 三次商环中单占据三次项及 $L_1$ 双激发平方恒为零；自然数二项式形式下任意 $m \ge 7$ 的严格维数不等式；6 个关键有理矩阵精确秩（$m=4,5,6$）；能量束伴随恒等式、21 次首项系数与五轨道过剩算术（`998`）；六轨道二平面行列式变换、五参数秩三截面恒等式、三次因式和零阻碍、三阶标量矩阵秩阻碍以及六轨道最终次数与边界算术（`722,024`、`13,280,615`、`12,558,592`、`12,557,300`） | [lean/Excitation.lean](lean/Excitation.lean)、[lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean)、[lean/SpinRanks.lean](lean/SpinRanks.lean)、[lean/SixOrbital.lean](lean/SixOrbital.lean)、[lean/Cofactor.lean](lean/Cofactor.lean)、[lean/AxiomAudit.lean](lean/AxiomAudit.lean) |
| **Python 精确代数**（SymPy / python-flint） | 费米 CAR 符号、Gram 投影与 Fock/PSS 乘法表逐项核对；四轨道单变量消元（`21 / 20 / 20`）；五轨道降激发极化恒等式及模 101 曲线满秩/可控性检验；六轨道五个 Macaulay 切片秩、各分支雅可比与横向二次阻碍、基曲线证书、II 支局部化（`28,464`）、物理矩阵束判别式及边界切片；RCCS 精确局部化与 Segre 求和 | [scripts/fock.py](scripts/fock.py)、[scripts/m4_elimination.py](scripts/m4_elimination.py)、[scripts/check_geometry.py](scripts/check_geometry.py)、[scripts/conic.py](scripts/conic.py)、[scripts/six_fiber.py](scripts/six_fiber.py)、[scripts/six_partial_transpose.py](scripts/six_partial_transpose.py)、[scripts/g20.py](scripts/g20.py)、[scripts/physical_boundary.py](scripts/physical_boundary.py)、[scripts/lowering_spectrum.py](scripts/lowering_spectrum.py)、[scripts/ccs_chern.py](scripts/ccs_chern.py) |
| **Julia 区间算术**（`HomotopyContinuation.jl`） | 在精确有理算例上用 Krawczyk 区间算术隔离并认证互异非奇异解的下界：$m=4$（`20`、`20`）、$m=5$（`1,024`、`998`）、$m=6$（物理下界 **17,469** 根）及 RCCS `(2,4)`、`(2,5)`、`(2,6)`、`(3,6)` | [experiments/lifted.jl](experiments/lifted.jl)、[experiments/m6_physical_lower.jl](experiments/m6_physical_lower.jl)、[experiments/ccs_physical.jl](experiments/ccs_physical.jl)、[experiments/ccs_dense.jl](experiments/ccs_dense.jl) |
| **书面代数几何证明** | $\mathrm{GL}_3$ 轨道分类、高度定理 / 正则序列 / Serre $R_1+S_2$ 正规性、六轨道五分支分类、两次吹起、基曲线正则嵌入 / 双覆盖分歧与伴随公式、Birkhoff–Grothendieck 全局生成与 Fulton 过剩相交（`48 - 22 = 26`）、六轨道物理边界扰动、任意尺寸结式公式、Grassmannian 逐层余秩吹起与 Bott 局部化 | [docs/CCD_ZH.md](docs/CCD_ZH.md)、[docs/SIX_FIBER_ZH.md](docs/SIX_FIBER_ZH.md)、[docs/SIX_DEGREE_II_ZH.md](docs/SIX_DEGREE_II_ZH.md)、[docs/G20_ZH.md](docs/G20_ZH.md)、[docs/PHYSICAL_BOUNDARY_ZH.md](docs/PHYSICAL_BOUNDARY_ZH.md)、[docs/CCS_ZH.md](docs/CCS_ZH.md)、[docs/PROOF_BOUNDARY_ZH.md](docs/PROOF_BOUNDARY_ZH.md)、[docs/RESULTANT.md](docs/RESULTANT.md) |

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
│   ├── PHYSICAL_BOUNDARY_ZH.md / .md # 六轨道物理边界谱判据与上下界证明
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
