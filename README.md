# Spin-Adapted Coupled Cluster Geometry: Complete Intersection Threshold, Six-Orbital Non-CI Degree, and Exact CC Degrees

> **Resolving the core algebraic-geometric gaps left open by Faulstich–Sverrisdóttir ([arXiv:2601.16646v3](https://arxiv.org/abs/2601.16646v3), *Algebraic Geometry for Spin-Adapted Coupled Cluster Theory*)**: complete classification of four-electron spin-adapted CCD complete intersections ($`m \in \{4,5\}`$ vs. $`m \ge 6`$), exact physical RCCD degrees **20** and **998** (including the excess rational quartic curve at infinite energy), the exact **six-orbital non-CI projective degree 722,024** with dense/block degrees **13,280,615** / **12,558,592** and certified physical bounds **17,469–12,557,300**, plus general finite localization formulas for spin-adapted CCS ($`\nu_2(\mathrm{Gr}(k,m))`$) for all $`1 \le k < m`$.

**Coupled-Cluster Algebraic Geometry Trilogy:**
[Spin-Orbital Four-Electron CCD (FGNP, arXiv:2602.16580v2)](https://github.com/CXY-one/four-electron-ccd-conjectures) · [Grassmannian Graph Ideals (BSS, arXiv:2310.15474)](https://github.com/CXY-one/bss-conjecture-14) · **Spin-Adapted RCCD & RCCS (this repository)**

[中文总览 (`README_ZH.md`)](README_ZH.md) · [Six-Orbital Release Notes (`RELEASE_NOTES.md`)](RELEASE_NOTES.md) · [Four-Electron RCCD Proofs (`docs/CCD.md`)](docs/CCD.md) · [Six-Orbital Zero Fiber (`docs/SIX_FIBER.md`)](docs/SIX_FIBER.md) · [Six-Orbital Degree 722,024 (`docs/G20.md`)](docs/G20.md) · [Six-Orbital Physical Bounds (`docs/PHYSICAL_BOUNDARY.md`)](docs/PHYSICAL_BOUNDARY.md) · [General RCCS Proofs (`docs/CCS.md`)](docs/CCS.md) · [Source Audit (`docs/SOURCE_AUDIT.md`)](docs/SOURCE_AUDIT.md)

---

## 1. What Problem Does This Solve?

Most practical electronic-structure calculations use **closed-shell spin-adapted ($`\mathrm{SU}(2)`$-singlet)** coupled cluster theory (RCCS / RCCD) rather than the much larger spin-orbital formulation. In [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) (building on the excitation-ring presentation of Price–Stelzer–Sverrisdóttir, [arXiv:2601.06295](https://arxiv.org/abs/2601.06295)), Faulstich and Sverrisdóttir showed that restricting to the $`\mathrm{SU}(2)`$-invariant sector shrinks the Hilbert-space dimension to the Narayana number $`N(m+1,k+1)`$ and slashes the number of homotopy paths by orders of magnitude.

However, their framework left three major theoretical questions open:

1. **Four-electron RCCD complete intersection and six-orbital degree ($`k=2`$, $`m \ge 4`$):** For spin-orbital four-electron CCD, complete intersection survives up to $`n = 12`$ spin orbitals ([FGNP](https://github.com/CXY-one/four-electron-ccd-conjectures)). What is the exact complete-intersection threshold for the spin-adapted truncation variety $`V_{\{2\}}^{\mathrm{SU}(2)}`$, and what are the exact projective and CC degrees at $`m = 6`$ (all-electron $`\mathrm{LiH}`$ / frozen-core $`\mathrm{H_2O}`$, $`n = 12`$ spin orbitals)?
2. **Why do the physical RCCD degrees drop to 20 and 998?** Table 1 of [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) reports numerical RCCD degrees of **20** ($`m=4`$) and **998** ($`m=5`$), whereas the generic dense-matrix formula gives **21** and **1,087**—and even imposing the Slater–Condon selection rule $`H_{04} = 0`$ still leaves **1,024** at $`m = 5`$. Where do the missing **26** roots go?
3. **Exact spin-adapted CCS degrees beyond one electron pair:** [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) identified $`V_{\{1\}}^{\mathrm{SU}(2)} \cong \nu_2(\mathrm{Gr}(k,m))`$ for all $`(k,m)`$, but proved an exact CC degree formula only for $`k = 1`$ ($`\mathrm{CCdeg}(\nu_2(\mathbb{P}^{m-1})) = 2^m - 1`$). What are the exact RCCS degrees for all $`1 \le k < m`$, both for generic dense symmetric matrices and for generic physical two-body integrals?

---

## 2. Main Results

### Part A — Four-Electron Spin-Adapted CCD ($`k = 2`$, $`m \ge 4`$ Spatial Orbitals)

In the projective space $`\mathbb{P}(\mathbb{C} \oplus R_2 \oplus R_4)`$ of reference, double, and quadruple singlet coordinates (with $`D = (m-2)(2m-3)`$ double amplitudes and $`s = N(m-1,3) = \frac{(m-1)(m-2)^2(m-3)}{12}`$ quadruple quadrics), **the spin-adapted truncation variety $`V_{\{2\}}^{\mathrm{SU}(2)}`$ is a scheme-theoretic complete intersection if and only if $`m \in \{4, 5\}`$**.

For all $`m \ge 4`$, the homogeneous prime ideal is the saturation $`(u y - Q(t)) : u^\infty`$. At $`m = 4, 5`$, the $`s`$ quadrics themselves generate this prime ideal and define a normal, Cohen–Macaulay variety. Unlike spin-orbital CCD (where $`n = 12`$ survives), **complete intersection already fails at $`m = 6`$** ($`n = 12`$ spin orbitals)—yet by classifying all five components of its zero fiber and computing the degree and arithmetic genus of the curve at infinity, we determine the exact non-CI projective degree (**722,024**) and both the dense symmetric (**13,280,615**) and $`H_{04} = 0`$ block (**12,558,592**) RCCD degrees.

All counts below are complex isolated solution counts on the fixed-reference affine chart; the physical ensemble is the complexification of independent real symmetric one-electron integrals $`h_{pq}`$ and eightfold-symmetric spatial two-electron integrals $`v_{pqrs}`$.

| Spatial orbitals $`m`$ | Amplitudes $`D`$ / Quadrics $`s`$ | $`\dim Q^{-1}(0)`$ | $`\deg V_{\{2\}}^{\mathrm{SU}(2)}`$ | Dense symmetric RCCD | Only $`H_{04} = 0`$ | Physical 2-body RCCD | Complete intersection? |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **$`4`$** ($`n=8`$) | $`10 / 1`$ | $`9`$ (irreducible) | **$`2`$** | **$`21`$** | **$`20`$** | **$`20`$** | **Yes** (smooth quadric, normal, CM) |
| **$`5`$** ($`n=10`$) | $`21 / 6`$ | $`15`$ (irreducible) | **$`64`$** | **$`1{,}087`$** | **$`1{,}024`$** | **$`998`$** | **Yes** (prime CI, normal, CM) |
| **$`6`$** ($`n=12`$) | $`36 / 20`$ | **$`18`$** (5 components) | **$`722{,}024`$** | **$`13{,}280{,}615`$** | **$`12{,}558{,}592`$** | **$`17{,}469`$ to $`12{,}557{,}300`$** | **No** (five-component zero fiber) |
| **$`\ge 7`$** ($`n \ge 14`$) | $`D(m) / s(m)`$ | $`\ge \binom{m-1}{2}`$ | Open | Open | Open | Open | **No** (fixed-occupied subspace $`L_1`$) |

> **Status at $`m = 6`$ (see [RELEASE_NOTES.md](RELEASE_NOTES.md) for the full summary):**
> * **Solved exactly:** The five-component zero-fiber classification (dimensions $`18, 18, 18, 16, 16`$), the defective multidegree $`g_{19} = 481{,}920`$, the projective degree $`b = g_{20} = \deg V = \mathbf{722{,}024}`$, the dense symmetric degree $`1{,}006{,}207 + 17 b = \mathbf{13{,}280{,}615}`$, and the $`H_{04}=0`$ block degree $`1{,}006{,}208 + 16 b = \mathbf{12{,}558{,}592}`$ ([docs/SIX_FIBER.md](docs/SIX_FIBER.md), [docs/SIX_DEGREE_II.md](docs/SIX_DEGREE_II.md), [docs/G20.md](docs/G20.md)).
> * **Certified physical bounds:** A single exact rational physical witness yields **17,469** Krawczyk interval-certified distinct nonsingular affine roots ([verification/six_physical_lower.log](verification/six_physical_lower.log)), while deducting at least **1,292** boundary roots ($`1{,}260`$ on the three-virtual locus plus $`32`$ on the paired locus) lowers the upper bound to **12,557,300** ([docs/PHYSICAL_BOUNDARY.md](docs/PHYSICAL_BOUNDARY.md)).
> * **Still open:** The exact physical two-body RCCD degree at $`m = 6`$ (total intersection multiplicity along the degree-6 and degree-10 singular pairing loci at infinite energy, plus any finite-energy graph boundary), normality and Cohen–Macaulayness in the non-CI range, and evaluated degrees for $`m \ge 7`$ (see [docs/RESULTANT.md](docs/RESULTANT.md) for a general multivariate resultant formula). The two monodromy counts in [arXiv:2601.16646v3, §§5.3–5.4](https://arxiv.org/html/2601.16646v3) ($`11{,}920{,}113`$ and $`11{,}920{,}154`$, differing by $`41`$) remain uncertified numerical counts; how many roots either run missed is still unknown.

---

### Part B — General Spin-Adapted CCS ($`\nu_2(\mathrm{Gr}(k,m))`$ for All $`1 \le k < m`$)

Let $`G = \mathrm{Gr}(k,m)`$, $`d = k(m-k)`$, $`H = c_1(\det S^*)`$, and let $`\Gamma \subset G \times \mathbb{P}^d`$ be the graph closure of the reference affine chart $`U = \binom{I}{X} \mapsto (U, [1:X])`$ with second-factor hyperplane class $`L`$. For **every** $`1 \le k < m`$, the generic dense-symmetric and generic physical two-body (eightfold-symmetric ERI) RCCS degrees are

```math
N_{\mathrm{sym}}(k,m) = \sum_{i=0}^{d} \int_{\Gamma} L^{d-i}(2H)^i, \qquad N_{\mathrm{phys}}(k,m) = \int_{\Gamma} c_d(TG \otimes \mathcal{O}(L)).
```

Resolving $`\Gamma`$ via successive determinantal corank blowups and applying equivariant Bott localization reduces both integrals to an explicit, exact rational sum over subsets and pivot sequences ([scripts/ccs_chern.py](scripts/ccs_chern.py)).

| $`(k, m)`$ | Dense symmetric RCCS ($`N_{\mathrm{sym}}`$) | Physical 2-body RCCS ($`N_{\mathrm{phys}}`$) | Independent computational check |
| :---: | :---: | :---: | :--- |
| $`(1, m)`$ *(baseline)* | $`2^m - 1`$ | $`2^m - 1`$ | Matches [arXiv:2601.16646](https://arxiv.org/abs/2601.16646) (both ensembles coincide at $`k = 1`$) |
| **$`(2, 4)`$** | **$`61`$** | **$`41`$** | Both Julia Krawczyk-certified; $`N_{\mathrm{sym}}`$ also matched by Segre pushforward |
| **$`(2, 5)`$** | **$`621`$** | **$`231`$** | Both Julia Krawczyk-certified; $`N_{\mathrm{sym}}`$ also matched by Segre pushforward |
| **$`(2, 6)`$** | **$`6{,}997`$** | **$`1{,}245`$** | Both Julia Krawczyk-certified; $`N_{\mathrm{sym}}`$ also matched by Segre pushforward |
| **$`(2, 7)`$** | **$`84{,}213`$** | **$`6{,}371`$** | Exact localization sum (`ccs_chern.py`); $`N_{\mathrm{sym}}`$ matched by `ccs_dense.py` |
| **$`(3, 6)`$** | **$`41{,}983`$** | **$`3{,}483`$** | Physical $`3{,}483`$ Julia Krawczyk-certified; dense $`41{,}983`$ from exact sum |
| **$`(3, 7)`$** | **$`3{,}704{,}387`$** | **$`47{,}979`$** | Exact localization sum (`ccs_chern.py`) |

For $`k = 1`$ the two ensembles agree ($`2^m - 1`$), whereas starting immediately at $`k = 2`$ the physical two-body degree drops strictly below the dense symmetric degree ($`41 < 61`$, $`231 < 621`$, $`1{,}245 < 6{,}997`$).

---

## 3. How the Proofs Work (5-Step Roadmap)

### Step 1 — Representation Theory and Complete Intersection at $`m = 4, 5`$ ([docs/CCD.md](docs/CCD.md))

With $`U = (\mathbb{C}^2)^*`$ and $`W = \mathbb{C}^{m-2}`$, the Cauchy decomposition of the Price–Stelzer–Sverrisdóttir excitation ring gives

```math
R_2 = (\mathrm{Sym}^2 U \otimes \mathrm{Sym}^2 W) \oplus (\det U \otimes \wedge^2 W), \qquad R_4 = (\det U)^2 \otimes S_{22} W,
```

with $`Q(t)`$ the projection of $`t^2 / 2`$ onto $`R_4`$.

* At **$`m = 4`$**, $`Q`$ is a single nondegenerate quadric on $`\mathbb{C}^{10}`$ (rank $`10`$, determinant $`3 / 65536`$), giving a smooth quadric hypersurface of degree $`2`$.
* At **$`m = 5`$**, $`R_4^* \cong \mathrm{Sym}^2(\wedge^2 \mathbb{C}^3)`$ has only **three nonzero $`\mathrm{GL}_3(\mathbb{C})`$-orbits** (ranks $`1, 2, 3`$ as $`3 \times 3`$ symmetric matrices, projective dimensions $`2, 4, 5`$). Their induced quadratic forms on $`\mathbb{C}^{21}`$ have exact ranks **$`10, 14, 21`$** (machine-checked in [lean/SpinRanks.lean](lean/SpinRanks.lean)), bounding the Jacobian rank-drop locus by $`\max(2+11, 4+7, 5+0) = 13`$. Hence every component of $`Q^{-1}(0)`$ has exact dimension $`15`$, the six quadrics form a regular sequence, Serre's $`R_1 + S_2`$ yields normality and irreducibility, and the naive boundary at $`u = 0`$ has dimension $`15 + 6 - 1 = 20 < 21`$ — giving a normal, Cohen–Macaulay prime complete intersection of degree **$`64`$**.

### Step 2 — Why Complete Intersection Breaks at $`m \ge 6`$ ([docs/CCD.md](docs/CCD.md), [docs/PROOF_BOUNDARY.md](docs/PROOF_BOUNDARY.md))

* At **$`m \ge 7`$**, the pure single-occupied subspace $`L_1 = \mathrm{span}\{X_{1,b} X_{1,c}\}`$ satisfies $`T_2^2 = 0`$ identically (verified in [lean/Excitation.lean](lean/Excitation.lean)), creating a linear cone at $`u = 0`$ of dimension $`\binom{m-1}{2} + N(m-1,3) - 1 > D(m)`$ (verified for all $`m \ge 7`$ in [lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean)).
* At **$`m = 6`$**, varying a 3-dimensional virtual hyperplane $`W' \subset W = \mathbb{C}^4`$ (a $`\mathbb{P}^3`$ family) carries the 15-dimensional $`m = 5`$ zero fiber on each $`W'`$. Because a generic tensor in that fiber has full support $`W'`$ (uniquely recoverable from single-index contractions), this sweeps out a **$`15 + 3 = 18`$-dimensional** component inside $`Q^{-1}(0)`$, producing a boundary locus at $`u = 0`$ of dimension at least $`18 + 20 - 1 = \mathbf{37} > 36`$. Since $`I_1 = 0`$ (by polarization) and $`I_2`$ already contains $`s`$ linearly independent quadrics, any height-$`s`$ complete-intersection ideal would have to be generated by those exact $`s`$ quadrics — contradicting the 37-dimensional boundary.

### Step 3 — Explaining the 26 Missing Roots at $`m = 5`$: $`1{,}087 \to 1{,}024 \to 998`$ ([docs/CCD.md](docs/CCD.md))

Compactifying energy as $`[e : t] \in \mathbb{P}^1`$ defines a rank-$`6`$ kernel bundle $`K = \ker[e I - t A, -t B] \subset \mathcal{O}_{\mathbb{P}^1}^{28}`$ of degree $`-22`$.

* For dense symmetric matrices ($`H_{04} \ne 0`$), the quadratic graph multidegrees $`g_i = 2^{\min(i,6)}`$ sum to **$`1{,}087`$**.
* Imposing $`H_{04} = 0`$ divides out $`t^2`$ from all six equations, yielding six sections of the globally generated line bundle $`\mathcal{O}_{\mathbb{P}(K)}(2H - 2f)`$ with intersection number $`2^6(22 - 6) = \mathbf{1{,}024}`$.
* For a **physical two-body Hamiltonian**, the reference energy row $`\ell`$ and the $`H_{24}`$ block $`C`$ come from the *same* two-body lowering tensor. On paired virtual states $`y = v(w)`$ ($`\nu_2(\mathbb{P}^2) \subset \mathbb{P}^5`$), this forces $`Q(C y) = \frac{1}{2}(\ell C y) y`$ ([scripts/check_geometry.py](scripts/check_geometry.py)), embedding the plane conic $`\{\ell C v(w) = 0\}`$ as a **smooth rational quartic curve $`T \subset \mathbb{P}(K)`$** at infinite energy ($`t = 0`$).
* Along $`T`$, $`c_1(E|_T) = 6 \times 8 = 48`$, $`\deg N_{T/\mathbb{P}(K)} = 6 \times 4 - 2 = 22`$, and $`\mathbb{F}_{101}`$ minor-gcd checks ([scripts/conic.py](scripts/conic.py)) certify Jacobian rank $`5`$ everywhere along $`T`$ (clean excess intersection). Fulton's formula yields the upper bound $`1{,}024 - (48 - 22) = \mathbf{998}`$, attained by **998** Krawczyk-certified roots on an exact dyadic-rational witness.

### Step 4 — Cracking Six Orbitals ($`m = 6`$): $`\deg V = 722{,}024`$, Exact Dense/Block Degrees, and Physical Bounds ([docs/SIX_FIBER.md](docs/SIX_FIBER.md), [docs/G20.md](docs/G20.md), [docs/PHYSICAL_BOUNDARY.md](docs/PHYSICAL_BOUNDARY.md))

* **Zero-fiber classification and $`g_{19}`$:** The affine zero fiber $`Q^{-1}(0) \subset \mathbb{C}^{36}`$ decomposes into exactly **five irreducible components** of dimensions $`18, 18, 18, 16, 16`$. The three top-dimensional components have reduced projective degrees **$`6{,}752`$** (hyperplane family, generic multiplicity $`2`$), **$`400`$** (Type I), and **$`28{,}464`$** (Type II, computed via partial transpose and Bott localization in [docs/SIX_DEGREE_II.md](docs/SIX_DEGREE_II.md)). This determines the first defective multidegree:

  ```math
  g_{19} = 2^{19} - 2 \cdot 6{,}752 - 400 - 28{,}464 = 481{,}920.
  ```

* **Exact projective degree $`g_{20} = \deg V = 722{,}024`$:** On a general 20-dimensional slice, the residual base locus at infinity is a curve of total degree $`d = 2 \cdot 6{,}752 + 400 + 28{,}464 = 42{,}368`$ and arithmetic genus $`239{,}221`$ (computed via adjunction, ribbon normal bundles, and double-cover ramification in [docs/G20.md](docs/G20.md)). The blowup formula yields $`b = g_{20} = \mathbf{722{,}024}`$, immediately giving the exact dense symmetric degree $`1{,}006{,}207 + 17 b = \mathbf{13{,}280{,}615}`$ and the exact $`H_{04} = 0`$ block degree $`1{,}006{,}208 + 16 b = \mathbf{12{,}558{,}592}`$.
* **Physical two-body bounds:** At infinite energy, a generic physical root forces a $`6 \times 6`$ operator to have either a zero eigenvalue (degree $`6`$) or three eigenvalues summing to zero (degree $`10`$). Four cuts of the three-virtual locus ($`640 + 272 + 272 + 76 = 1{,}260`$) plus $`32`$ paired-state roots persist disjointly in a common deformation, deducting at least $`1{,}292`$ roots to give $`N_{\mathrm{phys}} \le \mathbf{12{,}557{,}300}`$. Tracking $`32{,}768`$ paths on one exact rational witness with joint conjugate Krawczyk certification yields $`N_{\mathrm{phys}} \ge \mathbf{17{,}469}`$.

### Step 5 — General RCCS Degrees via Equivariant Corank Blowups ([docs/CCS.md](docs/CCS.md))

For dense symmetric matrices, matching the reference-and-singles projection of $`H_{\mathrm{el}}\psi`$ (class $`2H`$) to the line $`[1:X]`$ yields the multidegree sum $`N_{\mathrm{sym}}`$. For physical two-body integrals, similarity transformation $`e^{-T_1} H e^{T_1}`$ turns the singles residual into the biorthogonal Fock equation $`(-X, I) F(P) U = 0`$, compactifying to a section of $`TG \otimes \mathcal{O}(L)`$ on $`\Gamma`$. Two explicit eightfold-symmetric ERI subfamilies — $`w^{\otimes 4}`$ and $`(a a^T)\otimes(b b^T) + (b b^T)\otimes(a a^T)`$ — prove pointwise surjectivity onto every fiber including $`u = 0`$. Recursively blowing up the corank strata of the $`(k-1)`$-minor base ideal from $`r_{\max}`$ down to $`r = 2`$ yields smooth centers and the exact Bott localization sum in [scripts/ccs_chern.py](scripts/ccs_chern.py).

---

## 4. Honest Verification Scope: Lean 4 vs. External Checks vs. Written Proofs

> **Transparency note:** Just like our companion [four-electron CCD repository](https://github.com/CXY-one/four-electron-ccd-conjectures), this work combines **written complex algebraic geometry, Lean 4.19.0 machine-checked finite certificates, and exact Python / Julia computations** — it is **not** an end-to-end Lean formalization of Krull's height theorem, Serre normality, Fulton's excess intersection formula, blowup adjunction, or equivariant Bott localization. All results have **not** undergone independent peer review.

All **22 public Lean 4 theorems** compile cleanly under `Lean 4.19.0` + `mathlib v4.19.0` with `lake --wfail build` (zero warnings, zero `sorry`), using exclusively Lean's three standard axioms (`propext`, `Classical.choice`, `Quot.sound`).

| Layer | Verified Scope | Key Files |
| :--- | :--- | :--- |
| **Lean 4.19.0** *(22 audited theorems)* | PSS cubic-quotient nilpotence ($`L_1`$ square-zero); natural-number binomial boundary obstruction for all $`m \ge 7`$; six exact rational matrix ranks ($`m=4,5,6`$); energy-pencil cofactor identity, degree-$`21`$ leading coefficient, and $`m=5`$ excess arithmetic (`998`); $`m=6`$ two-plane determinant change, five-parameter rank-3 sectional identity, depressed-cubic triple-sum obstruction, scalar-matrix rank obstruction, and final six-orbital degree/bound arithmetic (`722,024`, `13,280,615`, `12,558,592`, `12,557,300`) | [lean/Excitation.lean](lean/Excitation.lean), [lean/SpinAdaptedCC.lean](lean/SpinAdaptedCC.lean), [lean/SpinRanks.lean](lean/SpinRanks.lean), [lean/SixOrbital.lean](lean/SixOrbital.lean), [lean/Cofactor.lean](lean/Cofactor.lean), [lean/AxiomAudit.lean](lean/AxiomAudit.lean) |
| **Python exact algebra** *(SymPy / python-flint)* | CAR Fock action, Gram projections, Fock vs. PSS table equivalence; $`m=4`$ univariate eliminations (`21 / 20 / 20`); $`m=5`$ polarized lowering identity & $`\mathbb{F}_{101}`$ conic rank-5 / controllability checks; $`m=6`$ Macaulay slice ranks, component Jacobians, transverse quadratic obstruction, sectional curve certificates, Type II localization (`28,464`), physical pencil discriminant & boundary slices; RCCS localization & Segre sums | [scripts/fock.py](scripts/fock.py), [scripts/m4_elimination.py](scripts/m4_elimination.py), [scripts/check_geometry.py](scripts/check_geometry.py), [scripts/conic.py](scripts/conic.py), [scripts/six_fiber.py](scripts/six_fiber.py), [scripts/six_partial_transpose.py](scripts/six_partial_transpose.py), [scripts/g20.py](scripts/g20.py), [scripts/physical_boundary.py](scripts/physical_boundary.py), [scripts/lowering_spectrum.py](scripts/lowering_spectrum.py), [scripts/ccs_chern.py](scripts/ccs_chern.py) |
| **Julia interval arithmetic** *(`HomotopyContinuation.jl`)* | Krawczyk-certified distinct nonsingular root lower bounds on exact rational witnesses: $`m=4`$ (`20`, `20`), $`m=5`$ (`1,024`, `998`), $`m=6`$ (**17,469** physical roots), and RCCS `(2,4)`, `(2,5)`, `(2,6)`, `(3,6)` | [experiments/lifted.jl](experiments/lifted.jl), [experiments/m6_physical_lower.jl](experiments/m6_physical_lower.jl), [experiments/ccs_physical.jl](experiments/ccs_physical.jl), [experiments/ccs_dense.jl](experiments/ccs_dense.jl) |
| **Written algebraic geometry** | $`\mathrm{GL}_3`$ orbit classification, Krull height / regular sequences / Serre $`R_1 + S_2`$ normality, $`m=6`$ five-component zero-fiber classification, two blowups, regular embedding, ramification & adjunction for $`g_{20}`$, Birkhoff–Grothendieck global generation, Fulton excess intersection (`48 - 22 = 26`), physical boundary deformation at $`m=6`$, general resultant formula, and recursive Grassmannian corank blowups + Bott localization | [docs/CCD.md](docs/CCD.md), [docs/SIX_FIBER.md](docs/SIX_FIBER.md), [docs/SIX_DEGREE_II.md](docs/SIX_DEGREE_II.md), [docs/G20.md](docs/G20.md), [docs/PHYSICAL_BOUNDARY.md](docs/PHYSICAL_BOUNDARY.md), [docs/CCS.md](docs/CCS.md), [docs/PROOF_BOUNDARY.md](docs/PROOF_BOUNDARY.md), [docs/RESULTANT.md](docs/RESULTANT.md) |

Verification logs: [Python (`verification/python.log`)](verification/python.log) · [Lean (`verification/lean.log`)](verification/lean.log) · [Six-orbital Julia interval log (`verification/six_physical_lower.log`)](verification/six_physical_lower.log) · [Archived full run (`verification/reproduce.log`)](verification/reproduce.log)

---

## 5. Repository Map

```text
.
├── README.md / README_ZH.md          # English & Chinese project guides
├── RELEASE_NOTES.md                  # Bilingual six-orbital RCCD release summary
├── LICENSE / NOTICE.md               # MIT license, third-party credits & AI assistance disclosure
├── reproduce.py                      # One-command runner for Python, Julia, and Lean verification
├── requirements.txt                  # Python dependencies (SymPy, NumPy, python-flint)
├── Project.toml / Manifest.toml      # Pinned Julia 1.11 environment (HomotopyContinuation 2.24.1)
├── docs/
│   ├── CCD.md / CCD_ZH.md            # Four-electron RCCD complete intersection & m=4,5 degree proofs
│   ├── SIX_FIBER.md / _ZH.md         # Six-orbital five-component zero-fiber classification & g_19
│   ├── SIX_DEGREE_II.md / _ZH.md     # Exact degree 28,464 of the Type II component
│   ├── G20.md / G20_ZH.md            # Six-orbital projective degree 722,024 via sectional genus
│   ├── PHYSICAL_BOUNDARY.md / _ZH.md # Six-orbital physical boundary spectral criterion & bounds
│   ├── CCS.md / CCS_ZH.md            # General (k,m) RCCS proofs & localization formulas
│   ├── PROOF_BOUNDARY.md / _ZH.md    # Large-m (m ≥ 7) boundary obstruction & minimal-generator proof
│   ├── RESULTANT.md                  # Effective multivariate resultant formula for all m
│   └── SOURCE_AUDIT.md               # Version-locked arXiv audit (SHA-256 hashes & equation anchors)
├── lean/                             # Self-contained Lean 4.19.0 + mathlib v4.19.0 project
│   ├── Excitation.lean               # PSS cubic quotient ring & pure-occupied nilpotence
│   ├── SpinAdaptedCC.lean            # Natural-number Narayana boundary inequality & excess arithmetic
│   ├── SpinRanks.lean                # Machine-checked rational matrix ranks (split-rank certificates)
│   ├── SixOrbital.lean               # Two-plane determinant, rank-3 sectional identity & m=6 arithmetic
│   ├── Cofactor.lean                 # Adjugate energy-pencil kernel & degree-21 coefficient drop
│   └── AxiomAudit.lean               # #print axioms audit covering all 22 public theorems
├── scripts/                          # Exact Python (SymPy / FLINT) algebra & certificate scripts
├── experiments/                      # Julia HomotopyContinuation interval-certification scripts
└── verification/                     # Captured Python, Lean, and Julia verification logs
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
python reproduce.py --only python              # All 10 Python (SymPy / FLINT) certificate stages
python reproduce.py --only julia               # m=4,5 and RCCS Krawczyk interval certifications
python reproduce.py --only six-physical-lower  # Six-orbital 32,768-path interval lower bound (17,469 roots)
python reproduce.py --only lean                # lake --wfail build + 22-theorem axiom audit
```

Note: `experiments/lifted.jl` uses lifted quadruple coordinates with a 2-homogeneous start system, requiring only `1,408` paths for the full dense $`m = 5`$ RCCD solve.

---

[MIT License](LICENSE) · [Attribution and AI Assistance (`NOTICE.md`)](NOTICE.md)
