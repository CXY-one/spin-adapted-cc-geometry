# Spin-adapted coupled-cluster geometry

**Coupled-cluster algebraic geometry trilogy** · [Spin-orbital four-electron CCD (FGNP, arXiv:2602.16580v2)](https://github.com/CXY-one/four-electron-ccd-conjectures) · [Grassmannian graph ideals (BSS, arXiv:2310.15474)](https://github.com/CXY-one/bss-conjecture-14) · **Spin-adapted RCCD and RCCS (this repository)**

[中文指南](README_ZH.md) · [CCD proofs](docs/CCD.md) · [CCS proofs and finite sums](docs/CCS.md) · [Source audit](docs/SOURCE_AUDIT.md) · [Verification log](verification/reproduce.log)

The four-electron doubles truncation ideal is a scheme-theoretic complete intersection exactly at **four and five spatial orbitals**. Its homogeneous prime ideal in every size is the saturation of the homogenized graph quadrics by the reference coordinate. At four and five orbitals the quadrics generate the prime ideal; its coordinate ring is normal and Cohen–Macaulay. The physical parameter family uses the complexification of real symmetric one-body and eightfold-symmetric spatial two-body integrals.

| Spatial orbitals | Dimension of affine zero fiber | Projective degree | Dense symmetric RCCD | Only the reference-to-quadruple row set to zero | Physical integral RCCD |
|---:|---:|---:|---:|---:|---:|
| 4 | 9, irreducible | 2 | 21 | 20 | 20 |
| 5 | 15, irreducible | 64 | 1087 | 1024 | 998 |
| 6 | at least 18 | strictly below $2^{20}$ | at most 18,874,366 | open | 998 to 17,825,792 |

At five orbitals the physical projection creates a smooth conic embedded as a rational quartic at energy infinity. The six equations contribute first Chern number 48 there, the normal bundle has degree 22, and the clean excess contribution of 26 accounts for $1024-998$. Interval certificates attain the resulting upper bound. At six orbitals a varying virtual hyperplane carries an 18-dimensional zero-fiber family. Its boundary rules out a complete-intersection ideal. For seven and more orbitals the pure occupied-row obstruction already suffices. Exact projective and dense degrees, normality and CM in the non-CI range, the whole six-orbital base fiber, and the exact six-orbital physical count remain open here. The published counts differing by 41 are numerical observations.

For singles, [the proof](docs/CCS.md) gives two explicit finite sums for all $1\le k<m$. They evaluate the weighted graph multidegrees and the top Chern number of the twisted Grassmann tangent bundle, respectively.

| Occupied pairs, orbitals | Dense symmetric RCCS | Physical RCCS |
|---|---:|---:|
| $(1,m)$ (published baseline) | $2^m-1$ | $2^m-1$ |
| 2, 4 | 61 | 41 |
| 2, 5 | 621 | 231 |
| 2, 6 | 6997 | 1245 |
| 3, 6 | 41983 | 3483 |

For one occupied pair the two degrees agree. In each of the four examples with two or more occupied pairs, the physical degree is strictly smaller than the dense degree. Julia interval checks cover those four physical instances and the three dense instances with $k=2$. The last dense count uses the exact localization sum. Some unstructured cubic path trackers report failed paths; certified distinct roots provide lower bounds and the geometric formulas supply the generic counts.

An effective [resultant formula](docs/RESULTANT.md) for every size computes the non-CI projective and dense degrees by coefficient extraction. Evaluated values beyond five orbitals remain open.

## Verification scope

- Lean 4.19 verifies pure-row nilpotence in the presented quotient, the binomial obstruction, explicit rational ranks, cofactor and leading-coefficient algebra, and the integer excess calculation. The build treats warnings as errors. The audit checks every public theorem against `propext`, `Classical.choice`, `Quot.sound`.
- Python constructs the CAR action, Gram projections, exact energy polynomials, two independent multiplication tables, and the full-rank checks along a projective conic. Julia certifies actual roots using interval arithmetic.
- The rank-stratum dimension argument, normality, complete intersections, graph degrees, excess intersection, genericity, and fixed-point integration are written proofs. These research results have not received independent peer review.

## Reproduce

Install Python 3.10+, Julia 1.11 and the Lean 4.19 toolchain. Run in this directory:

```powershell
python -m pip install -r requirements.txt
python reproduce.py
```

Use `--only python`, `--only julia` or `--only lean` for individual checks. The Julia manifest locks HomotopyContinuation 2.24.1. First-time dependency setup needs network access. See the Chinese guide for the full coverage table.


[MIT license](LICENSE) · [Attribution and AI assistance](NOTICE.md)
