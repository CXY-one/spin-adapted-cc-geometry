# 自旋适配耦合簇代数几何：完全交临界点、过剩相交与精确 CC Degree

> **系统解答 Faulstich–Sverrisdóttir（[arXiv:2601.16646](https://arxiv.org/abs/2601.16646)，*Algebraic Geometry for Spin-Adapted Coupled Cluster Theory*）留下的核心理论空白**：完整刻画四电子自旋适配 CCD 截断簇的完全交充要范围（$m \in \{4,5\}$ vs. $m \ge 6$）、从几何上严格推导出原文 Table 1 的物理 RCCD 次数 **20** 与 **998**（揭示能量无穷远处的过剩有理四次曲线），并对任意 $1 \le k < m$ 给出自旋适配 CCS（$\nu_2(\operatorname{Gr}(k,m))$）的双口径精确有限求和公式。

**耦合簇代数几何三部曲**：
[无自旋四电子 CCD（FGNP，arXiv:2602.16580v2）](https://github.com/CXY-one/four-electron-ccd-conjectures) · [Grassmannian 图理想（BSS，arXiv:2310.15474）](https://github.com/CXY-one/bss-conjecture-14) · **自旋适配 RCCD 与 RCCS（本仓库）**

[English Main Guide (`README.md`)](README.md) · [四电子 RCCD 完整证明 (`docs/CCD_ZH.md`)](docs/CCD_ZH.md) · [一般 RCCS 完整证明 (`docs/CCS_ZH.md`)](docs/CCS_ZH.md) · [大轨道边界阻障 (`docs/PROOF_BOUNDARY_ZH.md`)](docs/PROOF_BOUNDARY_ZH.md) · [任意尺寸结式公式 (`docs/RESULTANT.md`)](docs/RESULTANT.md) · [文献与口径审计 (`docs/SOURCE_AUDIT.md`)](docs/SOURCE_AUDIT.md) · [完整复现日志 (`verification/reproduce.log`)](verification/reproduce.log)

---

## 一、这个问题在研究什么？（通俗导读）

在真实量子化学计算中，闭壳层分子几乎都采用**自旋适配（$\mathrm{SU}(2)$ 单态）**耦合簇方法（RCCS / RCCD），而非参数维度大得多的无自旋轨道版本。在 [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) 中，Faulstich 与 Sverrisdóttir（结合 Price–Stelzer–Sverrisdóttir [arXiv:2601.06295](https://arxiv.org/abs/2601.06295) 的激发环表示）将单态希尔伯特空间刻画为维数为 Narayana 数 $N(m+1,k+1)$ 的交换 Artinian 环，把同伦求解路径数压缩了数个量级。

然而，该文在代数几何理论上留下了三个鲜明的核心悬念：

1. **四电子自旋适配 CCD（$k=2$）何时是完全交？** 在无自旋四电子 CCD 中，完全交一直坚持到了 $n = 12$ 个自旋轨道（见姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures)）。换到自旋适配截断簇 $V_{\{2\}}^{\mathrm{SU}(2)}$ 后，**$m = 6$（全电子 $\mathrm{LiH}$ 与冻核 $\mathrm{H_2O}$，同样对应 $n = 12$ 自旋轨道）还能保住完全交吗？**
2. **Table 1 里的 `20` 和 `998` 究竟从何而来？** 按一般稠密对称矩阵公式，$m = 4, 5$ 的复解数应为 **21** 与 **1087**；即便按 Slater–Condon 规则设 $H_{04} = 0$，$m = 5$ 也还有 **1024** 个解。**物理二体哈密顿量里凭空消失的那 26 个解到底去了哪里？**
3. **多电子对（$k \ge 2$）自旋适配 CCS 的精确解数是多少？** 原文证明了 $V_{\{1\}}^{\mathrm{SU}(2)} \cong \nu_2(\operatorname{Gr}(k,m))$，但精确 CC degree 只证到了 $k = 1$ 的 $2^m - 1$，对所有 $k \ge 2$ 完全空白。

---

## 二、核心结果总览

### 部分 A：四电子自旋适配 CCD（$k = 2$，空间轨道数 $m \ge 4$）

在参考、双激发与四激发构成的射影空间 $\mathbb{P}(\mathbb{C} \oplus R_2 \oplus R_4)$ 中（双激发变量数 $D = (m-2)(2m-3)$，四激发二次方程数 $s = N(m-1,3) = \frac{(m-1)(m-2)^2(m-3)}{12}$），我们证明：

> **四电子自旋适配 CCD 截断簇 $V_{\{2\}}^{\mathrm{SU}(2)}$ 是概形完全交，当且仅当空间轨道数 $m = 4$ 或 $5$。**

对任意 $m \ge 4$，截断簇的齐次素理想都是饱和理想 $(u y - Q(t)) : u^\infty$。当 $m = 4, 5$ 时，原始 $s$ 个二次式本身就生成该素理想，且齐次坐标环正规、Cohen–Macaulay。与无自旋四电子 CCD 形成强烈对比的是：**自旋适配情形在 $m = 6$（$n = 12$ 自旋轨道）就已打破完全交！**

下表均计数固定参考仿射图上的一般复解数；其中物理二体口径取独立实对称单电子积分 $h_{pq}$ 与八重对称空间双电子积分 $v_{pqrs}$ 的复代数化：

| 空间轨道数 $m$ | 双激发 $D$ / 四激发 $s$ | 仿射零纤维 $\dim Q^{-1}(0)$ | 截断簇射影次数 | 稠密对称 RCCD | 仅设 $H_{04}=0$ | 物理二体 RCCD | 是否完全交 |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **$4$**（$n=8$） | $10 \;/\; 1$ | $9$（单支不可约） | **$2$** | **$21$** | **$20$** | **$20$** | **是**（光滑二次超曲面、正规、CM） |
| **$5$**（$n=10$） | $21 \;/\; 6$ | $15$（单支不可约） | **$64$** | **$1087$** | **$1024$** | **$998$** | **是**（素完全交、正规、CM） |
| **$6$**（$n=12$） | $36 \;/\; 20$ | $\ge 18$ | **严格小于 $2^{20}$** | $\le 18{,}874{,}366$ | 待定 | $998$ 至 $17{,}825{,}792$ | **否**（变动三维虚超平面族阻障） |
| **$\ge 7$**（$n \ge 14$） | $D(m) \;/\; s(m)$ | $\ge \binom{m-1}{2}$ | 待定 | 待定 | 待定 | 待定 | **否**（单占据线性子空间 $L_1$ 阻障） |

> **诚实说明仍待解决的问题**：六轨道完整零纤维分支、非完全交区（$m \ge 6$）的精确射影次数、正规性/CM 性以及六轨道精确物理 RCCD 次数仍未解决。原文对 $m=6$（全电子 $\mathrm{LiH}$ 与冻核 $\mathrm{H_2O}$）的两次 monodromy 计算分别得到 $11{,}920{,}113$ 与 $11{,}920{,}154$（相差 $41$），但未附完备性证书，故目前无法据此推出确切漏根数。表中 $m=6$ 物理下界 $998$ 来自五轨道认证见证的严格延拓；另对任意 $m$ 给出了精确的[有限结式公式](docs/RESULTANT.md)，但 $m \ge 6$ 尚未完成整数求值。

---

### 部分 B：一般自旋适配 CCS（$\nu_2(\operatorname{Gr}(k,m))$，任意 $1 \le k < m$）

记 $G = \operatorname{Gr}(k,m)$、$d = k(m-k)$、$H = c_1(\det S^*)$，$\Gamma \subset G \times \mathbb{P}^d$ 为参考仿射图 $U = \binom{I}{X} \mapsto (U, [1:X])$ 的图闭包，$L$ 为第二因子的超平面类。对**任意** $1 \le k < m$，一般稠密对称矩阵与一般物理二体（八重对称 ERI）的 RCCS 复解数分别精确等于

$$N_{\mathrm{sym}}(k,m) = \sum_{i=0}^{d} \int_{\Gamma} L^{d-i}(2H)^i, \qquad N_{\mathrm{phys}}(k,m) = \int_{\Gamma} c_d\!\bigl(TG \otimes \mathcal{O}(L)\bigr).$$

通过对 Grassmannian 上各余秩层做逐次光滑吹起并应用等变 Bott 局部化，两式均化为只需有理数加乘除的显式有限求和（见 [scripts/ccs_chern.py](scripts/ccs_chern.py)）：

| $(k, m)$ | 稠密对称 RCCS ($N_{\mathrm{sym}}$) | 物理二体 RCCS ($N_{\mathrm{phys}}$) | 独立核验情况 |
| :---: | :---: | :---: | :--- |
| $(1, m)$（原文基线） | $2^m - 1$ | $2^m - 1$ | 还原 [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) 结论（单电子对时两口径相等） |
| **$(2, 4)$** | **$61$** | **$41$** | 两数均通过 Julia 区间算术认证；$N_{\mathrm{sym}}$ 另由 Segre 推前复核 |
| **$(2, 5)$** | **$621$** | **$231$** | 两数均通过 Julia 区间算术认证；$N_{\mathrm{sym}}$ 另由 Segre 推前复核 |
| **$(2, 6)$** | **$6{,}997$** | **$1{,}245$** | 两数均通过 Julia 区间算术认证；$N_{\mathrm{sym}}$ 另由 Segre 推前复核 |
| **$(2, 7)$** | **$84{,}213$** | **$6{,}371$** | 精确局部化求值（`ccs_chern.py`）；$N_{\mathrm{sym}}$ 另由 `ccs_dense.py` 复核 |
| **$(3, 6)$** | **$41{,}983$** | **$3{,}483$** | 物理数 $3{,}483$ 通过 Julia 区间认证；稠密数 $41{,}983$ 来自精确求和 |
| **$(3, 7)$** | **$3{,}704{,}387$** | **$47{,}979$** | 精确局部化求值（`ccs_chern.py`） |

当 $k = 1$ 时两种口径完全重合；**从 $k = 2$ 开始，物理二体 RCCS 次数立即严格低于稠密对称矩阵次数**（`41 < 61`、`231 < 621`、`1,245 < 6,997`）。

---

## 三、证明是如何做出来的？（四步核心思路）

### 第 1 步：表示论分解与 $m = 4, 5$ 的完全交和正规性（[docs/CCD_ZH.md](docs/CCD_ZH.md)）
记占据空间对偶 $U = (\mathbb{C}^2)^*$、虚轨道空间 $W = \mathbb{C}^{m-2}$。由 Cauchy 分解与 PSS 激发环截断得到
$$R_2 = (\operatorname{Sym}^2 U \otimes \operatorname{Sym}^2 W) \oplus (\det U \otimes \wedge^2 W), \qquad R_4 = (\det U)^2 \otimes S_{22} W,$$
四激发二次映射 $Q(t)$ 正是 $t^2 / 2$ 向 $R_4$ 的投影。
* **$m = 4$**：$Q$ 是 $\mathbb{C}^{10}$ 上满秩 10 的非退化二次型（行列式 $3 / 65536$），射影截断簇为次数 2 的光滑二次超曲面。
* **$m = 5$**：对偶四激发空间 $R_4^* \cong \operatorname{Sym}^2(\wedge^2 \mathbb{C}^3)$ 在 $\mathrm{GL}_3(\mathbb{C})$ 作用下仅有 **3 条非零轨道**（$3 \times 3$ 对称矩阵秩 $1, 2, 3$，射影维数 $2, 4, 5$），其诱导的 21 元二次型精确秩分别为 **$10, 14, 21$**（全部在 [lean/SpinRanks.lean](lean/SpinRanks.lean) 机器认证）。关联集维数立得雅可比降秩集维数至多 $\max(2+11, 4+7, 5+0) = 13$，从而 $Q^{-1}(0)$ 每支恰为 15 维、正则序列、由 Serre 判据 $R_1 + S_2$ 推出正规且单一不可约，无穷远边界维数 $15 + 6 - 1 = 20 < 21$，证得 $V_{\{2\}}^{\mathrm{SU}(2)}$ 为次数 **64** 的正规 Cohen–Macaulay 素完全交。

### 第 2 步：为什么 $m = 6$ 就已打破完全交？（[docs/CCD_ZH.md](docs/CCD_ZH.md)、[docs/PROOF_BOUNDARY_ZH.md](docs/PROOF_BOUNDARY_ZH.md)）
* **$m \ge 7$**：只激发占据轨道 1 的线性子空间 $L_1 = \operatorname{span}\{X_{1,b} X_{1,c}\}$ 因泡利不相容恒满足 $T_2^2 = 0$（已在 [lean/Excitation.lean](lean/Excitation.lean) 证明），在 $u = 0$ 产生维数 $\binom{m-1}{2} + N(m-1,3) - 1 > D(m)$ 的线性锥（已在 [lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean) 对任意 $m \ge 7$ 证明）。
* **$m = 6$**：虽然 $L_1$ 锥只有 29 维（$< 36$），但把四维虚轨道空间 $W = \mathbb{C}^4$ 中的三维超平面 $W' \subset W$ 在 $\mathbb{P}^3$ 上变动起来，每个 $W'$ 都承载一个 15 维的五轨道零纤维；而一般张量的最小虚支撑恰为 $W'$（可由单指标收缩唯一恢复），于是扫出 **$15 + 3 = 18$ 维零纤维族**！它在 $u = 0$ 上给出至少 $18 + 20 - 1 = \mathbf{37} > 36$ 维的边界集合。再由极化说明 $Q$ 的像张成 $R_4$，从而齐次素理想 $I$ 满足 $I_1 = 0$ 且已含 $s$ 个线性无关二次型：若 $I$ 是高度 $s$ 的完全交理想，这 $s$ 个二次型必张成其全部最小生成元，与额外边界矛盾，故彻底排除 $m = 6$ 为完全交的可能。

### 第 3 步：揭开五轨道“消失 26 解”之谜：$1087 \to 1024 \to 998$（[docs/CCD_ZH.md](docs/CCD_ZH.md)）
将能量紧化为 $[e : t] \in \mathbb{P}^1$，线性束 $[eI - tA,\, -tB]$ 的核给出秩 6、次数 $-22$ 的向量丛 $K \subset \mathcal{O}_{\mathbb{P}^1}^{28}$：
* **稠密对称矩阵（$H_{04} \ne 0$）**：二次图多重次数 $g_i = 2^{\min(i,6)}$ 求和即得 **1087**。
* **仅设 $H_{04} = 0$**：六个方程统一约去 $t^2$，成为 $\mathcal{O}_{\mathbb{P}(K)}(2H - 2f)$ 的六个截面，总相交数为 $\int (2H - 2f)^6 = 64 \times (22 - 6) = \mathbf{1024}$；且由 $B$ 满列秩推出 $K$ 的 Birkhoff–Grothendieck 分裂次数全 $\le -1$，故 $\mathcal{O}(2H - 2f)$ 全局生成。
* **物理二体哈密顿量**：参考能量行 $\ell$ 与 $H_{24}$ 块 $C$ 来自**同一个**二体降激发算符。对配对虚轨道态 $y = v(w)$（Veronese 曲面 $\nu_2(\mathbb{P}^2) \subset \mathbb{P}^5$），它强制满足代数恒等式 $Q(Cy) = \tfrac{1}{2}(\ell Cy)\,y$（[scripts/check_geometry.py](scripts/check_geometry.py) 逐项有理验算）。因此平面二次曲线 $\{\ell C v(w) = 0\}$ 的 Veronese 像——一条**光滑有理四次曲线 $T$**——必然落在能量无穷远（$t = 0$）的公共零点中！
* 沿 $T$ 的总一阶陈数为 $6 \times 8 = 48$，法丛次数为 $6 \times 4 - 2 = 22$，[scripts/conic.py](scripts/conic.py) 模 101 证明沿整条曲线 $6 \times 7$ 雅可比秩处处为 5（干净过剩相交）。由 Fulton 过剩相交公式与全局生成正性，仿射孤立根至多 $1024 - (48 - 22) = \mathbf{998}$；同一精确二进有理见证上，Julia 区间算术认证出 **998 个互异非奇异根**，上下界精确夹死 **998**！

### 第 4 步：任意 $(k, m)$ 自旋适配 RCCS 的等变吹起局部化（[docs/CCS_ZH.md](docs/CCS_ZH.md)）
稠密对称矩阵对应图上 $2H$ 与 $L$ 的加权多重次数求和；物理二体口径经相似变换 $e^{-T_1}He^{T_1}$ 化为双正交 Fock 残差 $(-X, I)F(P)U = 0$，自然紧化为 $TG \otimes \mathcal{O}(L)$ 的全局截面。我们显式构造两族八重对称 ERI（$w^{\otimes 4}$ 与 $(aa^T)\otimes(bb^T) + (bb^T)\otimes(aa^T)$），证明参数到图闭包 $\Gamma$ 上每一点（含边界 $u = 0$ 与参考点 $X = 0$）的纤维都满射。最后对占据投影的 $(k-1)$ 阶子式基理想从高余秩到余秩二依次吹起，在光滑消解上套用 Bott 不动点局部化，得到 [scripts/ccs_chern.py](scripts/ccs_chern.py) 中的显式精确有限和。

---

## 四、诚实核验边界：Lean 4 证明了什么 vs 书面证明承担了什么？

> **重要透明度声明**：与姊妹仓库 [four-electron-ccd-conjectures](https://github.com/CXY-one/four-electron-ccd-conjectures) 一致，本项目是**“高阶复代数几何书面证明 + Lean 4.19.0 机器认证有限证书 + Python / Julia 精确认证”**的组合，**不是**把高度定理、Serre 正规性、Fulton 过剩相交或 Grassmannian 等变局部化端到端形式化进 Lean 4。全部研究结论**尚未经过独立同行评议**。

Lean 工程包含 **16 项公开定理**，在 `Lean 4.19.0` + `mathlib v4.19.0` 下以 `lake --wfail build` 零警告、零 `sorry` 通过，仅依赖三个标准公理（`propext`、`Classical.choice`、`Quot.sound`）。

| 核验层 | 覆盖范围 | 对应文件 |
| :--- | :--- | :--- |
| **Lean 4.19.0**（16 条公理审计定理） | PSS 三次永久式商环中单占据三次项及 $L_1$ 双激发平方恒为零；自然数二项式形式下所有 $m \ge 7$ 的严格维数阻障不等式；6 个关键有理矩阵精确秩（$m=4$ 秩 10、$m=5$ 三条轨道秩 10/14/21 与零纤维雅可比秩 6、$m=6$ 雅可比秩 10）；能量束伴随恒等式、21 次首项系数与过剩整数运算 `998` | [lean/Excitation.lean](lean/Excitation.lean)、[lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean)、[lean/SpinRanks.lean](lean/SpinRanks.lean)、[lean/Cofactor.lean](lean/Cofactor.lean)、[lean/AxiomAudit.lean](lean/AxiomAudit.lean) |
| **Python 精确代数**（SymPy / python-flint） | 费米 CAR 符号与 Gram 投影、Fock 表与 PSS 永久式表逐项核对、四轨道三族有理单变量消元（`21 / 20 / 20`）与互素性、21 个降激发系数的极化恒等式、六轨道超平面零点（雅可比秩 17）、模 101 光滑曲线全曲线秩 5 及 PBH 可控性、RCCS 精确局部化与 Segre 求和 | [scripts/fock.py](scripts/fock.py)、[scripts/m4_elimination.py](scripts/m4_elimination.py)、[scripts/check_geometry.py](scripts/check_geometry.py)、[scripts/conic.py](scripts/conic.py)、[scripts/hyperplane.py](scripts/hyperplane.py)、[scripts/ccs_chern.py](scripts/ccs_chern.py)、[scripts/ranks.py](scripts/ranks.py) |
| **Julia 区间算术**（`HomotopyContinuation.jl`） | 在精确二进有理见证上用 Krawczyk 区间算术给出互异非奇异根的认证下界：$m=4$（`20`、`20`）、$m=5$（`1024`、`998`）及 RCCS `(2,4)`、`(2,5)`、`(2,6)`、`(3,6)` | [experiments/lifted.jl](experiments/lifted.jl)、[experiments/ccs_physical.jl](experiments/ccs_physical.jl)、[experiments/ccs_dense.jl](experiments/ccs_dense.jl) |
| **书面代数几何** | 物理模型到张量与 $\mathrm{GL}_3$ 轨道的识别、高度定理 / 正则序列 / Serre $R_1+S_2$ 正规性、$m=6$ 变动超平面族与极小生成元非完全交证明、Birkhoff–Grothendieck 全局生成与 Fulton 过剩相交（`48 - 22 = 26`）、任意尺寸结式公式、Grassmannian 逐层余秩吹起与 Bott 局部化 | [docs/CCD_ZH.md](docs/CCD_ZH.md)、[docs/CCS_ZH.md](docs/CCS_ZH.md)、[docs/PROOF_BOUNDARY_ZH.md](docs/PROOF_BOUNDARY_ZH.md)、[docs/RESULTANT.md](docs/RESULTANT.md) |

---

## 五、目录导航与一键复现

```text
.
├── README.md / README_ZH.md          # 中英文总览指南
├── LICENSE / NOTICE.md               # MIT 许可证、第三方文献归属与 AI 辅助声明
├── reproduce.py                      # 一键复现入口（串联 Python / Julia / Lean）
├── requirements.txt                  # Python 依赖（SymPy、NumPy、python-flint）
├── Project.toml / Manifest.toml      # 锁定的 Julia 1.11 依赖（HomotopyContinuation 2.24.1）
├── docs/
│   ├── CCD_ZH.md / CCD.md            # 四电子 RCCD 完全交判定与三种哈密顿量次数证明
│   ├── CCS_ZH.md / CCS.md            # 一般 (k,m) RCCS 证明与有限局部化公式
│   ├── PROOF_BOUNDARY_ZH.md / .md    # 大轨道（m ≥ 7）边界阻障与极小生成元证明
│   ├── RESULTANT.md                  # 任意尺寸非完全交范围的有限结式公式
│   └── SOURCE_AUDIT.md               # 锁定版本的 arXiv 文献审计（含 SHA-256 与公式锚点）
├── lean/                             # 自包含 Lean 4.19.0 + mathlib v4.19.0 形式化工程
│   ├── Excitation.lean               # PSS 三次商环与单占据子空间平方为零
│   ├── SpinAdaptedCC.lean            # Narayana 维数阻障不等式与过剩算术
│   ├── SpinRanks.lean                # 有理矩阵精确秩的分裂分解证书
│   ├── Cofactor.lean                 # 能量束伴随核向量与 21 次首项系数
│   └── AxiomAudit.lean               # 覆盖全部 16 条公开定理的公理审计入口
├── scripts/                          # Python 精确代数与有限域证书脚本
├── experiments/                      # Julia HomotopyContinuation 区间认证脚本
└── verification/                     # 已归档复现日志（python.log、reproduce.log）
```

**一键复现**（需安装 Python 3.10+、Julia 1.11 与 Lean 4.19.0 的 `lake`；首次运行需联网获取 mathlib 缓存与 Julia 依赖）：

```powershell
python -m pip install -r requirements.txt
python reproduce.py
```

也可按模块单独运行：

```powershell
python reproduce.py --only python   # 仅跑 Python (SymPy / FLINT) 精确代数与过剩曲线证书
python reproduce.py --only julia    # 仅跑 Julia Krawczyk 区间算术根认证（含五轨道 998 根）
python reproduce.py --only lean     # 仅编译 Lean 4.19 工程并审计全部 16 条公开定理
```

注：`experiments/lifted.jl` 采用抬升四激发坐标与双齐次分组，五轨道完整稠密启动仅需追踪 `1,408` 条路径。

---

[MIT 许可证](LICENSE) · [第三方归属与 AI 辅助声明 (`NOTICE.md`)](NOTICE.md)
