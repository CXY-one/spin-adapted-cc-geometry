# 自旋适配耦合簇的代数几何：完全交临界点、过剩相交与精确 CC Degree

对四电子单态，RCCD 截断簇恰在四、五个空间轨道时为完全交，对应的物理二体 RCCD 解数分别为 **20** 和 **998**。对于单激发模型 RCCS，本仓库还给出了适用于任意 $1 \le k < m$ 的有限求和公式。[Faulstich 与 Sverrisdóttir 的自旋适配模型](https://arxiv.org/abs/2601.16646v3)

**六个空间轨道时，RCCD 截断簇的射影次数为 722,024。** 一般稠密对称模型和仅设 $H_{04}=0$ 的一般分块模型分别有 **13,280,615** 和 **12,558,592** 个仿射根。一般物理二体模型的精确解数仍待确定，现有证书给出 $17{,}469 \le N_{\mathrm{phys}} \le 12{,}557{,}300$。[六轨道成果、证明与复现命令](RELEASE_NOTES.md)

**耦合簇代数几何三部曲**：
[无自旋四电子 CCD（FGNP，arXiv:2602.16580v2）](https://github.com/CXY-one/four-electron-ccd-conjectures) · [Grassmannian 图理想（BSS，arXiv:2310.15474）](https://github.com/CXY-one/bss-conjecture-14) · **自旋适配 RCCD 与 RCCS（本仓库）**

[English Main Guide (`README.md`)](README.md) · [四电子 RCCD 完整证明 (`docs/CCD_ZH.md`)](docs/CCD_ZH.md) · [一般 RCCS 完整证明 (`docs/CCS_ZH.md`)](docs/CCS_ZH.md) · [大轨道边界分析 (`docs/PROOF_BOUNDARY_ZH.md`)](docs/PROOF_BOUNDARY_ZH.md) · [任意轨道数结式公式 (`docs/RESULTANT.md`)](docs/RESULTANT.md) · [文献与口径核对 (`docs/SOURCE_AUDIT.md`)](docs/SOURCE_AUDIT.md) · [Python 核验日志](verification/python.log) · [Lean 核验日志](verification/lean.log) · [含 Julia 的历史全流程日志](verification/reproduce.log)

---

## 一、这项工作要解决什么问题？

在量子化学计算中，闭壳层分子通常采用**自旋适配（$\mathrm{SU}(2)$ 单态）**耦合簇方法（RCCS / RCCD），而不是维度大得多的无自旋轨道形式。Faulstich 与 Sverrisdóttir 在 [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) 中（结合 Price–Stelzer–Sverrisdóttir [arXiv:2601.06295](https://arxiv.org/abs/2601.06295) 提出的激发环构造），把单态多电子空间刻画为一个维数等于 Narayana 数 $N(m+1,k+1)$ 的交换 Artinian 环，将同伦求解需要追踪的路径数压缩了数个量级。

不过，原文在代数几何层面留下了三个核心悬念：

1. **四电子自旋适配 CCD（$k = 2$）在多少轨道以内才是完全交？** 在无自旋四电子 CCD 中，完全交性质一直保持到了 $n = 12$ 个自旋轨道（见姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures)）。换到自旋适配截断簇 $V_{\{2\}}^{\mathrm{SU}(2)}$ 后，对应全电子 $\mathrm{LiH}$ 和冻核 $\mathrm{H_2O}$ 的 **$m = 6$ 空间轨道（同样是 $n = 12$ 自旋轨道）还能保持完全交吗？**
2. **原文表 1 中的 `20` 和 `998` 究竟是怎么来的？** 如果用一般稠密对称矩阵来算，$m = 4, 5$ 的复数解个数分别是 **21** 和 **1087**；即便按照 Slater–Condon 规则强制令参考态与四激发的耦合块 $H_{04} = 0$，$m = 5$ 依然有 **1024** 个解。**换回真实二体电子哈密顿量时，少掉的那 26 个解到底去了哪里？**
3. **多电子对（$k \ge 2$）自旋适配 CCS 的精确解数是多少？** 原文已经证明单激发截断簇是 Grassmannian 的二次 Veronese 嵌入 $V_{\{1\}}^{\mathrm{SU}(2)} \cong \nu_2(\mathrm{Gr}(k,m))$，但精确 CC degree 只证到了单个电子对（$k = 1$）的 $2^m - 1$，对所有 $k \ge 2$ 尚属空白。

---

## 二、核心结论一览

### 第一部分：四电子自旋适配 CCD（$k = 2$，空间轨道数 $m \ge 4$）

在由参考态、双激发与四激发张成的射影空间 $\mathbb{P}(\mathbb{C} \oplus R_2 \oplus R_4)$ 中，双激发振幅有 $D = (m-2)(2m-3)$ 个，四激发给出 $s = N(m-1,3) = \frac{(m-1)(m-2)^2(m-3)}{12}$ 个二次方程。我们证明：

> **四电子自旋适配 CCD 截断簇 $V_{\{2\}}^{\mathrm{SU}(2)}$ 是完全交（概形意义下），当且仅当空间轨道数 $m = 4$ 或 $5$。**

无论轨道数 $m \ge 4$ 取多大，截断簇的齐次素理想都是饱和理想 $(u y - Q(t)) : u^\infty$。当 $m = 4$ 或 $5$ 时，这 $s$ 个二次方程本身就生成该素理想，且齐次坐标环既是正规环也是 Cohen–Macaulay 环。而令人意外的是，与无自旋四电子 CCD 不同，**自旋适配情形在 $m = 6$（$n = 12$ 自旋轨道）处就已经不再是完全交**。

下表统计固定参考态仿射图上的一般复数解个数；“物理二体”口径指将满足标准对称性的独立单电子积分 $h_{pq}$ 与八重对称空间双电子积分 $v_{pqrs}$ 推广到复数域（即一般物理二体电子哈密顿量）：

| 空间轨道数 $m$ | 双激发 $D$ / 四激发 $s$ | 仿射零纤维维数 $\dim Q^{-1}(0)$ | 截断簇射影次数 | 稠密对称矩阵 | 仅设 $H_{04}=0$ | 物理二体哈密顿量 | 是否为完全交 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **$4$**（$n=8$） | $10 / 1$ | $9$（不可约） | **$2$** | **$21$** | **$20$** | **$20$** | **是**（光滑二次超曲面、正规、CM） |
| **$5$**（$n=10$） | $21 / 6$ | $15$（不可约） | **$64$** | **$1087$** | **$1024$** | **$998$** | **是**（素完全交、正规、CM） |
| **$6$**（$n=12$） | $36 / 20$ | **18**（五支） | **$722{,}024$** | **$13{,}280{,}615$** | **$12{,}558{,}592$** | $17{,}469$ 至 $12{,}557{,}300$ | **否** |
| **$\ge 7$**（$n \ge 14$） | $D(m) / s(m)$ | $\ge \binom{m-1}{2}$ | 尚未确定 | 尚未确定 | 尚未确定 | 尚未确定 | **否**（单占据轨道子空间 $L_1$ 导致无穷远出现多余分支） |

**六轨道零纤维有五个不可约分支**，维数依次为 $18,18,18,16,16$。三支最高维分支的约化射影次数为 $6752,400,28464$。超平面分支在一般点有二重结构，所以第 19 个混合次数恰为 $2^{19}-2\cdot6752-400-28464=481920$。一般稠密与仅设 $H_{04}=0$ 的分块解数分别为 $1006207+17b$ 和 $1006208+16b$，其中 $b=g_{20}=\deg V=722024$。一般无穷远基曲线的次数为 42,368，算术亏格为 239,221，二者通过吹起公式给出这个整数。[最后一个混合次数的证明](docs/G20_ZH.md) · [六轨道证明](docs/SIX_FIBER_ZH.md) · [28,464 的交数计算](docs/SIX_DEGREE_II_ZH.md)

六轨道物理下界来自同一组积分上的 **17,469 个区间认证的互异非奇异根**。上界从分块计数扣除至少 **1,292** 个边界根，其中三虚轨道曲面占至少 1,260 个，配对态占至少 32 个。一般物理积分的无穷远零点落在六次与十次方程所确定的两个奇异集合的并中。边界总交重数以及非完全交范围的正规性和 Cohen–Macaulay 性仍待确定。原文两次 monodromy 报告 $11{,}920{,}113$ 和 $11{,}920{,}154$ 个解，各自遗漏的根数仍未知。[物理边界证明](docs/PHYSICAL_BOUNDARY_ZH.md) · [区间认证日志](verification/six_physical_lower.log) · [原文第 5.3–5.4 节](https://arxiv.org/html/2601.16646v3)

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

### 第 3 步：五轨道“消失 26 解”的几何真相：$1087 \to 1024 \to 998$（[docs/CCD_ZH.md](docs/CCD_ZH.md)）

把能量参数紧化到射影直线 $[e : t] \in \mathbb{P}^1$，线性矩阵束 $[eI - tA, -tB]$ 的核给出秩 6、次数 $-22$ 的向量丛 $K \subset \mathcal{O}_{\mathbb{P}^1}^{28}$：

* **一般稠密对称矩阵（$H_{04} \ne 0$）**：二次图的多重次数 $g_i = 2^{\min(i,6)}$ 求和即得 **1087**。
* **仅设 $H_{04} = 0$**：六个方程可以统一约去 $t^2$，化为线丛 $\mathcal{O}_{\mathbb{P}(K)}(2H - 2f)$ 的六个截面，总相交数恰好为 $\int (2H - 2f)^6 = 64 \times (22 - 6) = \mathbf{1024}$。此外，$B$ 满列秩保证了 $K$ 在 $\mathbb{P}^1$ 上的分裂次数全都不超过 $-1$，因而 $\mathcal{O}(2H - 2f)$ 全局生成。
* **真实物理二体哈密顿量**：参考态能量行 $\ell$ 与耦合块 $C = H_{24}$ 源自**同一个**二体降激发算符。对于配对虚轨道态 $y = v(w)$（构成 $\mathbb{P}^5$ 内的 Veronese 曲面 $\nu_2(\mathbb{P}^2)$），这一结构强制满足精确恒等式 $Q(Cy) = \frac{1}{2}(\ell Cy)y$（[scripts/check_geometry.py](scripts/check_geometry.py) 已在有理数上逐项验证）。于是平面二次曲线 $\{\ell C v(w) = 0\}$ 经 Veronese 映射变成一条**光滑有理四次曲线 $T$**，必然落在能量无穷远（$t = 0$）处六个方程的公共零点中。
* 沿曲线 $T$，六个方程对应线丛的总一阶陈数为 $6 \times 8 = 48$，曲线的法丛次数为 $6 \times 4 - 2 = 22$，且 [scripts/conic.py](scripts/conic.py) 在模 101 有限域上严格验证了沿整条曲线 $6 \times 7$ 雅可比矩阵处处满秩 5（无额外退化的干净过剩相交）。代入 Fulton 过剩相交公式，再结合全局生成线丛的非负性，立得仿射孤立根至多 $1024 - (48 - 22) = \mathbf{998}$ 个。最后，在同一个精确二进有理物理算例上，Julia 区间算术隔离并认证出 **998 个互异非奇异根**，上下界严丝合缝夹死 **998**。

### 第 4 步：任意 $(k, m)$ 自旋适配 RCCS 的吹起与局部化（[docs/CCS_ZH.md](docs/CCS_ZH.md)）

一般稠密对称矩阵对应图闭包 $\Gamma$ 上 $2H$ 与 $L$ 的加权多重次数之和；而物理二体情形下，经相似变换 $e^{-T_1}He^{T_1}$ 后，单激发方程化为双正交 Fock 残差 $(-X, I)F(P)U = 0$，自然延拓为 $\Gamma$ 上扭曲切丛 $TG \otimes \mathcal{O}(L)$ 的全局截面。通过构造两类显式的八重对称双电子积分（$w^{\otimes 4}$ 与 $(aa^T)\otimes(bb^T) + (bb^T)\otimes(aa^T)$），我们证明参数族在图闭包 $\Gamma$ 的每一点（包括无穷远边界 $u = 0$ 和参考点 $X = 0$）都满射到对应纤维。最后，对占据投影 $(k-1)$ 阶子式定义的基理想从高余秩向低余秩逐层光滑吹起，套用 Bott 不动点局部化公式，便得到 [scripts/ccs_chern.py](scripts/ccs_chern.py) 中的显式有理有限和。

---

## 四、不同层级的验证分工（Lean 4 vs. 数值/符号脚本 vs. 书面证明）

> **透明度说明**：与姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures) 一致，本项目采用**“高阶复代数几何书面证明 + Lean 4.19.0 机器认证有限证书 + Python / Julia 精确认证”**的混合验证路线，**并非**将高度定理、Serre 正规性、Fulton 过剩相交公式或 Grassmannian 等变局部化端到端形式化进 Lean 4。所有研究结果**尚未经过独立同行评议**。

Lean 工程中的 **22 项公开定理**均在 `Lean 4.19.0` + `mathlib v4.19.0` 下以 `lake --wfail build` 零警告、零 `sorry` 通过编译，仅依赖三个标准公理（`propext`、`Classical.choice`、`Quot.sound`）。

| 验证层级 | 承担的核验内容 | 关键文件 |
| :--- | :--- | :--- |
| **Lean 4.19.0**（22 条公理审计定理） | PSS 三次商环中单占据三次项及 $L_1$ 双激发平方恒为零；自然数二项式形式下任意 $m \ge 7$ 的严格维数不等式；6 个关键有理矩阵的精确秩（$m=4$ 秩 10、$m=5$ 三条轨道秩 10/14/21 与零纤维雅可比秩 6、$m=6$ 雅可比秩 10）；能量束伴随恒等式、21 次首项系数、过剩整数运算 `998`、三次因子恒等式、三阶标量矩阵的秩阻碍及六轨道上界算术 | [lean/Excitation.lean](lean/Excitation.lean)、[lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean)、[lean/SpinRanks.lean](lean/SpinRanks.lean)、[lean/Cofactor.lean](lean/Cofactor.lean)、[lean/AxiomAudit.lean](lean/AxiomAudit.lean) |
| **Python 精确代数**（SymPy / python-flint） | 费米 CAR 符号与 Gram 投影、Fock 表与 PSS 永久式表逐项核对、四轨道三族有理单变量消元（`21 / 20 / 20`）与互素性、21 个降激发系数的极化恒等式、六轨道超平面零点（雅可比秩 17）、模 101 光滑曲线全曲线秩 5 及 PBH 可控性、RCCS 精确局部化与 Segre 推前求和 | [scripts/fock.py](scripts/fock.py)、[scripts/m4_elimination.py](scripts/m4_elimination.py)、[scripts/check_geometry.py](scripts/check_geometry.py)、[scripts/conic.py](scripts/conic.py)、[scripts/hyperplane.py](scripts/hyperplane.py)、[scripts/ccs_chern.py](scripts/ccs_chern.py)、[scripts/ranks.py](scripts/ranks.py) |
| **Julia 区间算术**（`HomotopyContinuation.jl`） | 在精确二进有理算例上用 Krawczyk 区间算术隔离并认证互异非奇异解的下界：$m=4$（`20`、`20`）、$m=5$（`1024`、`998`）、$m=6$（物理下界 17,469）及 RCCS `(2,4)`、`(2,5)`、`(2,6)`、`(3,6)` | [experiments/lifted.jl](experiments/lifted.jl)、[六轨道区间认证](experiments/m6_physical_lower.jl)、[experiments/ccs_physical.jl](experiments/ccs_physical.jl)、[experiments/ccs_dense.jl](experiments/ccs_dense.jl) |
| **书面代数几何证明** | 物理模型到张量与 $\mathrm{GL}_3$ 轨道的识别、高度定理 / 正则序列 / Serre $R_1+S_2$ 正规性、$m=6$ 变动超平面族与极小生成元非完全交证明、Birkhoff–Grothendieck 全局生成与 Fulton 过剩相交（`48 - 22 = 26`）、任意尺寸结式公式、Grassmannian 逐层余秩吹起与 Bott 局部化 | [docs/CCD_ZH.md](docs/CCD_ZH.md)、[docs/CCS_ZH.md](docs/CCS_ZH.md)、[docs/PROOF_BOUNDARY_ZH.md](docs/PROOF_BOUNDARY_ZH.md)、[docs/RESULTANT.md](docs/RESULTANT.md) |

六轨道五分支分类、两次吹起及过剩几何采用书面证明。Lean 验证二平面行列式变换、五参数秩三截面恒等式以及最后的次数算术。基曲线的正则嵌入、双覆盖分歧与伴随公式采用书面证明。[基曲线证书](scripts/g20.py)Python 与 FLINT 重建五个满秩 Macaulay 切片、各支的雅可比和二阶阻碍、物理二次型束的判别式及有理数局部化求和。[Lean 恒等式](lean/SixOrbital.lean) · [六轨道证书](scripts/six_fiber.py) · [II 支交数](scripts/six_partial_transpose.py)

---

## 五、目录结构与一键复现

```text
.
├── README.md / README_ZH.md          # 中英文项目主页
├── LICENSE / NOTICE.md               # MIT 许可证、第三方文献归属与 AI 辅助声明
├── reproduce.py                      # 一键复现入口（串联 Python / Julia / Lean）
├── requirements.txt                  # Python 依赖（SymPy、NumPy、python-flint）
├── Project.toml / Manifest.toml      # 锁定的 Julia 1.11 依赖（HomotopyContinuation 2.24.1）
├── docs/
│   ├── CCD_ZH.md / CCD.md            # 四电子 RCCD 完全交判定与三种哈密顿量解数证明
│   ├── G20.md / G20_ZH.md            # 六轨道射影次数与基曲线的亏格
│   ├── PHYSICAL_BOUNDARY*          # 六轨道物理边界及解数界
│   ├── SIX_FIBER* / SIX_DEGREE_II*   # 六轨道五分支、分支次数与物理边界
│   ├── CCS_ZH.md / CCS.md            # 一般 (k,m) RCCS 证明与有限局部化公式
│   ├── PROOF_BOUNDARY_ZH.md / .md    # 大轨道（m ≥ 7）边界分析与极小生成元证明
│   ├── RESULTANT.md                  # 任意尺寸非完全交范围的有限结式公式
│   └── SOURCE_AUDIT.md               # 锁定版本的 arXiv 文献核对（含 SHA-256 与公式锚点）
├── lean/                             # 自包含 Lean 4.19.0 + mathlib v4.19.0 形式化工程
│   ├── Excitation.lean               # PSS 三次商环与单占据子空间平方为零
│   ├── SpinAdaptedCC.lean            # Narayana 维数不等式与过剩相交算术
│   ├── SpinRanks.lean                # 有理矩阵精确秩的分裂分解证书
│   ├── SixOrbital.lean               # 二平面行列式与秩三正规形的截面恒等式
│   ├── Cofactor.lean                 # 能量束伴随核向量与 21 次首项系数
│   └── AxiomAudit.lean               # 覆盖全部 22 条公开定理的公理审计入口
├── scripts/                          # Python 精确代数与有限域证书脚本
├── experiments/                      # Julia HomotopyContinuation 区间认证脚本
└── verification/                     # 当前 Python、Lean 核验及历史全流程日志
```

**一键复现**（需安装 Python 3.10+、Julia 1.11 与 Lean 4.19.0 的 `lake`；首次运行需联网获取 mathlib 缓存与 Julia 依赖）：

```powershell
python -m pip install -r requirements.txt
python reproduce.py
```

也可以按需单独运行某一环节：

```powershell
python reproduce.py --only python   # 仅跑 Python (SymPy / FLINT) 精确代数与过剩曲线证书
python reproduce.py --only six-physical-lower  # 单独复现六轨道物理下界的 32,768 条路径及区间认证
python reproduce.py --only julia    # 仅跑 Julia Krawczyk 区间算术根认证（含五轨道 998 根）
python reproduce.py --only lean     # 仅编译 Lean 4.19 工程并审计全部 22 条公开定理
```

注：`experiments/lifted.jl` 利用抬升四激发坐标与双齐次分组，五轨道完整稠密启动仅需追踪 `1,408` 条路径。

---

[MIT 许可证](LICENSE) · [第三方归属与 AI 辅助声明 (`NOTICE.md`)](NOTICE.md)
