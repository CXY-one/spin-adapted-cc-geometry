# m=4 Projected-Block Experiment

The experiment in `m4_block_degree.jl` uses the full-rank four-excitation quadratic form `q(x)=sum(x_i^2)`. Every nondegenerate quadratic form in ten complex variables is equivalent to this one by a linear coordinate change.

It samples a complex symmetric `(D+1) x (D+1)` block `A` and a coupling vector `b`, then solves

```text
A * (1,x) + b * q(x) = E * (1,x),  D=10.
```

The constrained run sets only the reference-to-quadruple coupling `b[1]`, corresponding to `H_{04}`, to zero. Both runs use the same seeded sample for all other coefficients.

| Model | Tracked paths | Finite solutions | Nonsingular solutions | At infinity | Failed paths |
| --- | ---: | ---: | ---: | ---: | ---: |
| General symmetric projected blocks | 2048 | 21 | 21 | 2027 | 0 |
| `H_{04}=0` projected blocks | 1024 | 20 | 20 | 1004 | 0 |

The first run was initially tested with the polyhedral start system and tracked all 2047 mixed-volume paths, yielding the same 21 roots. The repeatable script now uses the total-degree start system for both cases. The counts are numerical homotopy results for a generic sampled block model. They are evidence for the general-matrix versus single-block-constrained comparison, not a proof of the generic degree and not a calculation for the physical integral image.

Reproduce the two runs with:

```powershell
julia --project=. --startup-file=no experiments/m4_block_degree.jl
julia --project=. --startup-file=no experiments/m4_block_degree.jl --h04-zero
```
