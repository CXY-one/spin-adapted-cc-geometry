# Boundary Obstruction for the Naive Homogenization

Let `m>=4` and set `q=m-2`. The double-excitation space `R2` has dimension

```text
D = binomial(2q+1,2) = (m-2)(2m-3),
```

and the quadruple-excitation space `R4` has dimension

```text
s = N(m-1,3) = (m-1)(m-2)^2(m-3)/12.
```

Write `Q(t)=T2^2/2`. The affine RCCD truncation variety is the graph of `t -> Q(t)`, hence it has dimension `D`. Its projective closure `V` is irreducible of dimension `D`. Let `Y` be the naive homogenization cut out by the `s` equations `u*y_j=Q_j(t)`. Then `V` is contained in `Y`.

## Theorem

For every `m>=7`, the locus `Y` contains a closed subset in `u=0` whose dimension is strictly greater than `D`. Consequently, `Y` strictly contains `V` and the homogeneous prime ideal of `V` is not a complete-intersection ideal.

## Proof

Fix the first occupied index and let

```text
L1 = span{ X_{1,b} X_{1,c} : 1 <= b <= c <= q }.
```

The excitation ideal is generated in degree three. Its degree-two monomials are therefore linearly independent and `dim L1=binomial(q+1,2)=binomial(m-1,2)`. If all three occupied indices equal 1, the generalized permanent relation becomes `6 X_{1,a}X_{1,b}X_{1,c}=0`. In characteristic zero, every cubic monomial supported on occupied index 1 vanishes. Hence `Q(t)=0` for every `t` in `L1`.

At `u=0`, all equations of `Y` therefore vanish on the linear projective space `P(L1 plus R4)`. Its dimension is

```text
B(m) = binomial(m-1,2) + s - 1.
```

Substitution gives

```text
12 (B(m)-D) = m^4 - 8m^3 + 5m^2 + 38m - 60.
```

With `a=m-7`, the right-hand side equals

```text
a^4 + 20a^3 + 131a^2 + 304a + 108,
```

which is strictly positive when `m>=7`. Since `V` has dimension `D`, it cannot contain this higher-dimensional projective linear space. Thus `V` is a proper closed subset of `Y`.

It remains to exclude a complete intersection defined by another set of `s` equations. The ambient projective space `P(C plus R2 plus R4)` has dimension `D+s`, so `V` has codimension `s`. The degree-four component `R4` is spanned by products of four degree-one generators. Each such product splits into two degree-two monomials, so the products `T2*T2'` span `R4`. Polarization in characteristic zero shows that the squares `T2^2` span `R4` as well. The image of `Q` therefore spans `R4`, and the graph closure `V` has no nonzero linear equation in this ambient space.

Let `I` be the homogeneous prime ideal of `V`. It has height `s` and `I_1=0`. The original `s` quadrics `u*y_j-Q_j(t)` lie in `I_2` and are linearly independent because they contain distinct terms `u*y_j`. The ideal therefore requires at least `s` minimal quadratic generators. If it were a complete-intersection ideal, its height would force exactly `s` minimal homogeneous generators. All of them would be quadratic and the original `s` quadrics would span them. This would give `I=(u*y_j-Q_j(t))` and hence `V=Y`, contradicting the strict inclusion. Thus `I` is not a complete-intersection ideal.

## Verification boundary

Lean checks `pureSquare` in the presented quotient and the natural-binomial inequality `boundaryNarayana`. Dimension, saturation and the ideal-theoretic conclusions are written arguments. See [CCD.md](CCD.md) for the six-orbital hyperplane family.
