# Spin-Adapted Coupled Cluster Geometry: Complete Intersection Threshold, Excess Intersection, and Exact CC Degrees

For four-electron singlets, the RCCD truncation variety is a complete intersection exactly at four and five spatial orbitals. The corresponding physical root counts are **20** and **998**. The repository also gives finite formulas for spin-adapted singles (RCCS) for every $1 \le k < m$. [Faulstich and Sverrisdóttir’s spin-adapted model](https://arxiv.org/abs/2601.16646v3)

**At six spatial orbitals the RCCD truncation variety has projective degree 722,024.** The generic dense symmetric and $H_{04}=0$ block models have **13,280,615** and **12,558,592** affine roots, respectively. For generic physical two-body integrals, the exact count remains open within the certified bounds $17{,}469 \le N_{\mathrm{phys}} \le 12{,}557{,}300$. [Six-orbital results, proofs and reproduction commands](RELEASE_NOTES.md)

**Coupled-Cluster Algebraic Geometry Trilogy:**
[Spin-Orbital Four-Electron CCD (FGNP, arXiv:2602.16580v2)](https://github.com/CXY-one/four-electron-ccd-conjectures) · [Grassmannian Graph Ideals (BSS, arXiv:2310.15474)](https://github.com/CXY-one/bss-conjecture-14) · **Spin-Adapted RCCD & RCCS (this repository)**

[中文总览 (`README_ZH.md`)](README_ZH.md) · [Four-Electron RCCD Proofs (`docs/CCD.md`)](docs/CCD.md) · [General RCCS Proofs (`docs/CCS.md`)](docs/CCS.md) · [Large-$m$ Boundary Obstruction (`docs/PROOF_BOUNDARY.md`)](docs/PROOF_BOUNDARY.md) · [General Resultant Formula (`docs/RESULTANT.md`)](docs/RESULTANT.md) · [Source Audit (`docs/SOURCE_AUDIT.md`)](docs/SOURCE_AUDIT.md) · [Python verification](verification/python.log) · [Lean verification](verification/lean.log) · [Archived full run including Julia](verification/reproduce.log)

---

## 1. What Problem Does This Solve?

Most practical electronic-structure calculations use **closed-shell spin-adapted ($\mathrm{SU}(2)$-singlet)** coupled cluster theory (RCCS / RCCD) rather than the larger spin-orbital formulation. In [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) (building on the excitation-ring presentation of Price–Stelzer–Sverrisdóttir, [arXiv:2601.06295](https://arxiv.org/abs/2601.06295)), Faulstich and Sverrisdóttir showed that restricting to the $\mathrm{SU}(2)$-invariant sector shrinks the Hilbert-space dimension to the Narayana number $N(m+1,k+1)$ and slashes the number of homotopy paths by orders of magnitude.

However, their framework left three major theoretical questions open:

1. **Four-electron RCCD complete intersection ($k=2$, $m \ge 4$ spatial orbitals):** For spin-orbital four-electron CCD, complete intersection survives up to $n = 12$ spin orbitals ([FGNP](https://github.com/CXY-one/four-electron-ccd-conjectures)). What is the exact complete-intersection threshold for the spin-adapted truncation variety $V_{\{2\}}^{\mathrm{SU}(2)}$—in particular, does $m = 6$ (all-electron $\mathrm{LiH}$ / frozen-core $\mathrm{H_2O}$, $n = 12$ spin orbitals) remain a complete intersection?
2. **Why do the physical RCCD degrees drop to 20 and 998?** Table 1 of [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) reports numerical RCCD degrees of **20** ($m=4$) and **998** ($m=5$), whereas the generic dense-matrix formula gives **21** and **1087**—and even imposing the Slater–Condon selection rule $H_{04} = 0$ still leaves **1024** at $m = 5$. Where do the missing **26** roots go?
3. **Exact spin-adapted CCS degrees beyond one electron pair:** [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) identified $V_{\{1\}}^{\mathrm{SU}(2)} \cong \nu_2(\mathrm{Gr}(k,m))$ for all $(k,m)$, but proved an exact CC degree formula only for $k = 1$ ($\mathrm{CCdeg}(\nu_2(\mathbb{P}^{m-1})) = 2^m - 1$). What are the exact RCCS degrees for all $1 \le k < m$, both for generic dense symmetric matrices and for generic physical two-body integrals?

---

## 2. Main Results

### Part A — Four-Electron Spin-Adapted CCD ($k = 2$, $m \ge 4$ Spatial Orbitals)

In the projective space $\mathbb{P}(\mathbb{C} \oplus R_2 \oplus R_4)$ of reference, double, and quadruple singlet coordinates (with $D = (m-2)(2m-3)$ double amplitudes and $s = N(m-1,3) = \frac{(m-1)(m-2)^2(m-3)}{12}$ quadruple quadrics), **the spin-adapted truncation variety $V_{\{2\}}^{\mathrm{SU}(2)}$ is a scheme-theoretic complete intersection if and only if $m \in \{4, 5\}$**.

For all $m \ge 4$, the homogeneous prime ideal is the saturation $(u y - Q(t)) : u^\infty$. At $m = 4, 5$, the $s$ quadrics themselves generate this prime ideal and define a normal, Cohen–Macaulay variety. Crucially, unlike spin-orbital CCD (where $n = 12$ survives), **complete intersection already fails at $m = 6$** ($n = 12$ spin orbitals).

All counts below are complex solution counts on the fixed-reference affine chart; the physical ensemble is the complexification of independent real symmetric one-electron integrals $h_{pq}$ and eightfold-symmetric spatial two-electron integrals $v_{pqrs}$.

| Spatial orbitals $m$ | Amplitudes $D$ / Quadrics $s$ | $\dim Q^{-1}(0)$ | $\deg V_{\{2\}}^{\mathrm{SU}(2)}$ | Dense symmetric RCCD | Only $H_{04} = 0$ | Physical 2-body RCCD | Complete intersection? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **$4$** ($n=8$) | $10 / 1$ | $9$ (irreducible) | **$2$** | **$21$** | **$20$** | **$20$** | **Yes** (smooth quadric, normal, CM) |
| **$5$** ($n=10$) | $21 / 6$ | $15$ (irreducible) | **$64$** | **$1087$** | **$1024$** | **$998$** | **Yes** (prime CI, normal, CM) |
| **$6$** ($n=12$) | $36 / 20$ | **18** (five components) | **$722{,}024$** | **$13{,}280{,}615$** | **$12{,}558{,}592$** | $17{,}469$ to $12{,}557{,}300$ | **No** |
| **$\ge 7$** ($n \ge 14$) | $D(m) / s(m)$ | $\ge \binom{m-1}{2}$ | Open | Open | Open | Open | **No** (fixed-occupied linear subspace $L_1$) |

**The six-orbital zero fiber has five irreducible components**, of dimensions $18,18,18,16,16$. Its top components have reduced projective degrees $6752,400,28464$. The hyperplane component has generic multiplicity two, giving the exact mixed degree $g_{19}=2^{19}-2\cdot6752-400-28464=481920$. The dense symmetric and $H_{04}=0$ block counts are $1006207+17b$ and $1006208+16b$, respectively, where $b=g_{20}=\deg V=722024$. The curve at infinity has degree 42,368 and arithmetic genus 239,221, which determine the integer by the blowup formula. [Final multidegree](docs/G20.md) · [Six-orbital proof](docs/SIX_FIBER.md) · [Degree 28,464](docs/SIX_DEGREE_II.md)

The six-orbital lower bound comes from **17,469 interval-certified distinct nonsingular roots** of one physical Hamiltonian. The upper bound deducts at least **1,292** boundary roots from the general block count, with at least 1,260 on the three-virtual surface and 32 on the paired locus. A degree-six and a degree-ten equation describe the union of singular pairing loci that contains the generic infinite-energy boundary. The total boundary multiplicity and normality and Cohen–Macaulayness in the non-CI range remain open. The two published monodromy counts are $11{,}920{,}113$ and $11{,}920{,}154$. The number missed by each run is unknown. [Physical boundary proof](docs/PHYSICAL_BOUNDARY.md) · [Interval log](verification/six_physical_lower.log) · [Original paper, §§5.3–5.4](https://arxiv.org/html/2601.16646v3)

---

### Part B — General Spin-Adapted CCS ($\nu_2(\mathrm{Gr}(k,m))$ for All $1 \le k < m$)

Let $G = \mathrm{Gr}(k,m)$, $d = k(m-k)$, $H = c_1(\det S^*)$, and let $\Gamma \subset G \times \mathbb{P}^d$ be the graph closure of the reference affine chart $U = \binom{I}{X} \mapsto (U, [1:X])$ with second-factor hyperplane class $L$. For **every** $1 \le k < m$, the generic dense-symmetric and generic physical two-body (eightfold-symmetric ERI) RCCS degrees are

$$
N_{\mathrm{sym}}(k,m) = \sum_{i=0}^{d} \int_{\Gamma} L^{d-i}(2H)^i, \qquad N_{\mathrm{phys}}(k,m) = \int_{\Gamma} c_d(TG \otimes \mathcal{O}(L)).
$$

Resolving $\Gamma$ via successive determinantal corank blowups and applying equivariant Bott localization reduces both integrals to an explicit, exact rational sum over subsets and pivot sequences ([scripts/ccs_chern.py](scripts/ccs_chern.py)).

| $(k, m)$ | Dense symmetric RCCS ($N_{\mathrm{sym}}$) | Physical 2-body RCCS ($N_{\mathrm{phys}}$) | Independent computational check |
| :---: | :---: | :---: | :--- |
| $(1, m)$ *(baseline)* | $2^m - 1$ | $2^m - 1$ | Matches [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) (both ensembles coincide at $k = 1$) |
| **$(2, 4)$** | **$61$** | **$41$** | Both Julia Krawczyk-certified; $N_{\mathrm{sym}}$ also matched by Segre pushforward |
| **$(2, 5)$** | **$621$** | **$231$** | Both Julia Krawczyk-certified; $N_{\mathrm{sym}}$ also matched by Segre pushforward |
| **$(2, 6)$** | **$6{,}997$** | **$1{,}245$** | Both Julia Krawczyk-certified; $N_{\mathrm{sym}}$ also matched by Segre pushforward |
| **$(2, 7)$** | **$84{,}213$** | **$6{,}371$** | Exact localization sum (`ccs_chern.py`); $N_{\mathrm{sym}}$ matched by `ccs_dense.py` |
| **$(3, 6)$** | **$41{,}983$** | **$3{,}483$** | Physical $3{,}483$ Julia Krawczyk-certified; dense $41{,}983$ from exact sum |
| **$(3, 7)$** | **$3{,}704{,}387$** | **$47{,}979$** | Exact localization sum (`ccs_chern.py`) |

For $k = 1$ the two ensembles agree ($2^m - 1$), whereas starting immediately at $k = 2$ the physical two-body degree drops strictly below the dense symmetric degree ($41 < 61$, $231 < 621$, $1{,}245 < 6{,}997$).

---

## 3. How the Proofs Work (4-Step Roadmap)

### Step 1 — Representation Theory and Complete Intersection at $m = 4, 5$ ([docs/CCD.md](docs/CCD.md))

With $U = (\mathbb{C}^2)^*$ and $W = \mathbb{C}^{m-2}$, the Cauchy decomposition of the Price–Stelzer–Sverrisdóttir excitation ring gives

$$
R_2 = (\mathrm{Sym}^2 U \otimes \mathrm{Sym}^2 W) \oplus (\det U \otimes \wedge^2 W), \qquad R_4 = (\det U)^2 \otimes S_{22} W,
$$

with $Q(t)$ the projection of $t^2 / 2$ onto $R_4$.

* At **$m = 4$**, $Q$ is a single nondegenerate quadric on $\mathbb{C}^{10}$ (rank $10$, determinant $3 / 65536$), giving a smooth quadric hypersurface of degree $2$.
* At **$m = 5$**, $R_4 \cong \mathrm{Sym}^2(\wedge^2 \mathbb{C}^3)$ has only **three nonzero $\mathrm{GL}_3(\mathbb{C})$-orbits** (ranks $1, 2, 3$ as $3 \times 3$ symmetric matrices, projective dimensions $2, 4, 5$). Their induced quadratic forms on $\mathbb{C}^{21}$ have exact ranks **$10, 14, 21$** (machine-checked in [lean/SpinRanks.lean](lean/SpinRanks.lean)), bounding the Jacobian rank-drop locus by $\max(2+11, 4+7, 5+0) = 13$. Hence every component of $Q^{-1}(0)$ has exact dimension $15$, the six quadrics form a regular sequence, Serre's $R_1 + S_2$ yields normality and irreducibility, and the naive boundary at $u = 0$ has dimension $15 + 6 - 1 = 20 < 21$—giving a normal, Cohen–Macaulay prime complete intersection of degree **$64$**.

### Step 2 — Why Complete Intersection Already Breaks at $m = 6$ ([docs/CCD.md](docs/CCD.md), [docs/PROOF_BOUNDARY.md](docs/PROOF_BOUNDARY.md))

* At **$m \ge 7$**, the pure single-occupied subspace $L_1 = \mathrm{span}\{X_{1,b} X_{1,c}\}$ satisfies $T_2^2 = 0$ identically (verified in [lean/Excitation.lean](lean/Excitation.lean)), creating a linear cone at $u = 0$ of dimension $\binom{m-1}{2} + N(m-1,3) - 1 > (m-2)(2m-3) = D(m)$ (verified for all $m \ge 7$ in [lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean)).
* At **$m = 6$**, the $L_1$ cone only has dimension $29 < 36$, so it does not obstruct complete intersection—**yet complete intersection still fails!** Varying a 3-dimensional virtual hyperplane $W' \subset W = \mathbb{C}^4$ (a $\mathbb{P}^3$ family) carries the 15-dimensional $m = 5$ zero fiber on each $W'$. Because a generic tensor in that fiber has full support $W'$ (uniquely recoverable from its single-index contractions), this sweeps out a family of dimension **$15 + 3 = 18$** inside $Q^{-1}(0)$, producing a boundary locus at $u = 0$ of dimension at least $18 + 20 - 1 = \mathbf{37} > 36$. Since polarization implies $Q(R_2)$ spans $R_4$, the homogeneous ideal $I$ has $I_1 = 0$ and already contains $s$ linearly independent quadrics; any height-$s$ complete-intersection ideal would have to be generated by those exact $s$ quadrics, contradicting the excess boundary.

### Step 3 — Explaining the 26 Missing Roots at $m = 5$: $1087 \to 1024 \to 998$ ([docs/CCD.md](docs/CCD.md))

Compactifying energy as $[e : t] \in \mathbb{P}^1$ defines a rank-$6$ kernel bundle $K = \ker[e I - t A, -t B] \subset \mathcal{O}_{\mathbb{P}^1}^{28}$ of degree $-22$.

* For dense symmetric matrices ($H_{04} \ne 0$), the quadratic graph multidegrees $g_i = 2^{\min(i,6)}$ sum to **1087**.
* Imposing $H_{04} = 0$ lets all six equations divide out $t^2$, yielding six sections of $\mathcal{O}_{\mathbb{P}(K)}(2H - 2f)$ with total intersection number $\int_{\mathbb{P}(K)} (2H - 2f)^6 = 2^6(22 - 6) = \mathbf{1024}$. Full column rank of $B$ ensures all Birkhoff–Grothendieck summands of $K$ have degree $\le -1$, so $\mathcal{O}(2H - 2f)$ is globally generated.
* For a **physical two-body Hamiltonian**, the reference energy row $\ell$ and the $H_{24}$ block $C$ come from the *same* two-body lowering tensor. On paired virtual states $y = v(w)$ (the Veronese surface $\nu_2(\mathbb{P}^2) \subset \mathbb{P}^5$), this enforces the exact algebraic identity $Q(C y) = \frac{1}{2}(\ell C y) y$ (verified rationally in [scripts/check_geometry.py](scripts/check_geometry.py)). Consequently, the plane conic $\{\ell C v(w) = 0\}$ embeds as a **smooth rational quartic curve $T \subset \mathbb{P}(K)$** at infinite energy ($t = 0$) inside the zero locus of all six equations.
* Along $T$, the six line bundles have total degree $6 \times 8 = 48$, the normal bundle has degree $6 \times 4 - 2 = 22$, and exact $\mathbb{F}_{101}$ minor-gcd checks ([scripts/conic.py](scripts/conic.py)) certify Jacobian rank $5$ everywhere along $T$ (clean intersection). By Fulton's excess intersection formula and global generation, every affine root count is at most $1024 - (48 - 22) = \mathbf{998}$. On the same exact dyadic-rational physical witness, Julia Krawczyk interval arithmetic isolates **998 distinct nonsingular roots**, pinning the generic physical degree to **998**.

### Step 4 — General RCCS Degrees via Equivariant Corank Blowups ([docs/CCS.md](docs/CCS.md))

For dense symmetric matrices, matching the projected $(H_{\mathrm{el}}\psi)_{0,1}$ (class $2H$) to the line $[1:X]$ yields the multidegree sum $N_{\mathrm{sym}}$. For physical two-body integrals, similarity transformation $e^{-T_1} H e^{T_1}$ turns the singles residual into the biorthogonal Fock equation $(-X, I) F(P) U = 0$, which compactifies to a section of $TG \otimes \mathcal{O}(L)$ on $\Gamma$. Two explicit eightfold-symmetric ERI subfamilies—$w^{\otimes 4}$ for the symmetric part and $(a a^T)\otimes(b b^T) + (b b^T)\otimes(a a^T)$ for the skew part—prove pointwise surjectivity onto every fiber of $TG \otimes \mathcal{O}(L)$, including the entire boundary $u = 0$. Resolving the base ideal (the $(k-1)$-minors of the occupied projection) by recursively blowing up corank strata from $r_{\max}$ down to $r = 2$ yields smooth centers and the exact Bott localization sum implemented in [scripts/ccs_chern.py](scripts/ccs_chern.py).

---

## 4. Honest Verification Scope: Lean 4 vs. External Checks vs. Written Proofs

> **Transparency note:** Just like our companion [four-electron CCD repository](https://github.com/CXY-one/four-electron-ccd-conjectures), this work is a **hybrid of written complex algebraic geometry, Lean 4.19.0 machine-checked finite certificates, and exact Python / Julia computations**—it is **not** an end-to-end Lean formalization of Krull's height theorem, Serre normality, Fulton's excess intersection formula, or equivariant Bott localization. All results have **not** undergone independent peer review.

All **22 public Lean 4 theorems** compile cleanly under `Lean 4.19.0` + `mathlib v4.19.0` with `lake --wfail build` (zero warnings, zero `sorry`), using exclusively Lean's three standard axioms (`propext`, `Classical.choice`, `Quot.sound`).

| Layer | Verified Scope | Key Files |
| :--- | :--- | :--- |
| **Lean 4.19.0** *(22 audited theorems)* | Pure-occupied triple vanishing and $L_1$ square-zero in the PSS cubic quotient ring; natural-number binomial boundary obstruction for all $m \ge 7$; exact rational ranks ($m=4$ rank $10$, $m=5$ three orbit ranks $10,14,21$ and zero-fiber Jacobian rank $6$, $m=6$ Jacobian rank $10$); energy-pencil cofactor identity, degree-$21$ leading coefficient, and integer excess identity $998$, the depressed-cubic identity, the scalar-matrix rank obstruction, and the six-orbital bound arithmetic | [lean/Excitation.lean](lean/Excitation.lean), [lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean), [lean/SpinRanks.lean](lean/SpinRanks.lean), [lean/Cofactor.lean](lean/Cofactor.lean), [lean/AxiomAudit.lean](lean/AxiomAudit.lean) |
| **Python exact algebra** *(SymPy / python-flint)* | CAR Fock-space action, Gram projections, entrywise equivalence of Fock and PSS permanent tables, $m=4$ rational univariate eliminations (`21 / 20 / 20`) and coprimality, polarized lowering identity on all 21 coefficients, $m=6$ hyperplane zero point (Jacobian rank $17$), $\mathbb{F}_{101}$ smooth conic + full-curve rank-$5$ minor gcd + PBH controllability, and exact RCCS localization / Segre sums | [scripts/fock.py](scripts/fock.py), [scripts/m4_elimination.py](scripts/m4_elimination.py), [scripts/check_geometry.py](scripts/check_geometry.py), [scripts/conic.py](scripts/conic.py), [scripts/hyperplane.py](scripts/hyperplane.py), [scripts/ccs_chern.py](scripts/ccs_chern.py), [scripts/ranks.py](scripts/ranks.py) |
| **Julia interval arithmetic** *(`HomotopyContinuation.jl`)* | Krawczyk-certified distinct nonsingular root lower bounds on exact dyadic-rational witnesses: $m=4$ (`20`, `20`), $m=5$ (`1024`, `998`), $m=6$ (17,469 physical roots), and RCCS `(2,4)`, `(2,5)`, `(2,6)`, `(3,6)` | [experiments/lifted.jl](experiments/lifted.jl), [six-orbital interval run](experiments/m6_physical_lower.jl), [experiments/ccs_physical.jl](experiments/ccs_physical.jl), [experiments/ccs_dense.jl](experiments/ccs_dense.jl) |
| **Written algebraic geometry** | Identification of physical tensors and $\mathrm{GL}_3$ orbits, Krull height / regular sequences / Serre $R_1 + S_2$ normality, $m=6$ varying-hyperplane family & minimal-generator non-CI proof, Birkhoff–Grothendieck global generation & Fulton excess intersection (`48 - 22 = 26`), general resultant formula, and recursive Grassmannian corank blowups + Bott localization | [docs/CCD.md](docs/CCD.md), [docs/CCS.md](docs/CCS.md), [docs/PROOF_BOUNDARY.md](docs/PROOF_BOUNDARY.md), [docs/RESULTANT.md](docs/RESULTANT.md) |

The six-orbital classification, the two blowups and the physical boundary geometry use written proofs. Lean verifies the two-plane determinant change, the rank-three sectional identity and the final degree arithmetic. Regular embedding, ramification and adjunction use written proofs. [Sectional certificates](scripts/g20.py) Python and FLINT rebuild the five Macaulay slice ranks, component Jacobians, transverse quadratic obstruction, physical pencil discriminant and exact localization sums. [Lean identities](lean/SixOrbital.lean) · [Six-orbital certificates](scripts/six_fiber.py) · [Type II degree](scripts/six_partial_transpose.py)

---

## 5. Repository Map

```text
.
├── README.md / README_ZH.md          # English & Chinese guides
├── LICENSE / NOTICE.md               # MIT license, third-party credits & AI assistance disclosure
├── reproduce.py                      # One-command runner for Python, Julia, and Lean verification
├── requirements.txt                  # Python dependencies (SymPy, NumPy, python-flint)
├── Project.toml / Manifest.toml      # Pinned Julia 1.11 environment (HomotopyContinuation 2.24.1)
├── docs/
│   ├── CCD.md / CCD_ZH.md            # Four-electron RCCD complete intersection & degree proofs
│   ├── G20.md / G20_ZH.md            # Six-orbital degree from the sectional genus
│   ├── PHYSICAL_BOUNDARY*          # Six-orbital physical boundary and degree bound
│   ├── SIX_FIBER* / SIX_DEGREE_II*   # Six-orbital components, degrees and physical boundary
│   ├── CCS.md / CCS_ZH.md            # General (k,m) RCCS proofs & localization formulas
│   ├── PROOF_BOUNDARY.md / _ZH.md    # Large-m (m ≥ 7) boundary obstruction & minimal-generator proof
│   ├── RESULTANT.md                  # Effective multivariate resultant formula for all m
│   └── SOURCE_AUDIT.md               # Version-locked arXiv audit (SHA-256 hashes & equation anchors)
├── lean/                             # Self-contained Lean 4.19.0 + mathlib v4.19.0 project
│   ├── Excitation.lean               # PSS cubic quotient ring & pure-occupied nilpotence
│   ├── SpinAdaptedCC.lean            # Natural-number Narayana boundary inequality & excess arithmetic
│   ├── SpinRanks.lean                # Machine-checked rational matrix ranks (split-rank certificates)
│   ├── SixOrbital.lean               # Two-plane determinant and rank-three sectional identity
│   ├── Cofactor.lean                 # Adjugate energy-pencil kernel & degree-21 coefficient drop
│   └── AxiomAudit.lean               # #print axioms audit covering all 22 public theorems
├── scripts/                          # Exact Python (SymPy / FLINT) algebra & certificate scripts
├── experiments/                      # Julia HomotopyContinuation interval-certification scripts
└── verification/                     # Current Python and Lean checks and the archived full run
```

---

## 6. Quick Reproduction

**Prerequisites:** Python 3.10+, Julia 1.11, and the Lean 4.19.0 toolchain (`elan` / `lake`). First-time runs require network access to fetch mathlib prebuilt caches and Julia packages.

```powershell
python -m pip install -r requirements.txt
python reproduce.py
```

Run individual stages as needed:

```powershell
python reproduce.py --only python   # Exact SymPy / FLINT algebraic & conic certificates
python reproduce.py --only julia    # Krawczyk interval root certifications (including m=5 -> 998)
python reproduce.py --only six-physical-lower  # Six-orbital 32,768-path interval lower bound
python reproduce.py --only lean     # lake --wfail build + 22-theorem axiom audit
```

Note: `experiments/lifted.jl` uses lifted quadruple coordinates with a 2-homogeneous start system, requiring only `1,408` paths for the full dense $m = 5$ RCCD solve.

---

[MIT License](LICENSE) · [Attribution and AI Assistance (`NOTICE.md`)](NOTICE.md)
