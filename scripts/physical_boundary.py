"""Exact witnesses for the six-orbital physical boundary and its local schemes."""
from random import Random

import numpy as np
import sympy as sp
from flint import nmod_mat

from fock import ExcitationModel
from lowering_spectrum import check_common_line, check_spectrum
from physical_boundary_slice import check_boundary_slice, orbital_square
from six_fiber import paired_quadruple_coordinates


def check_invertible_pairing(model):
    rng = Random(43)
    x = sp.Matrix([rng.randrange(-6, 7) for _ in model.doubles])
    gram = model.gram[1:37, 1:37]
    y = sp.Matrix([(x.T*f*x)[0] for f in model.forms])
    dual_y = model.gram[37:, 37:]*y
    pairing = 2*gram.inv()*sum((a*f for a, f in zip(dual_y, model.forms)), sp.zeros(36))

    def mod(matrix):
        return nmod_mat([[int(v.p)*pow(int(v.q), -1, 101) % 101 for v in row]
                         for row in matrix.tolist()], 101)

    reduction = mod(pairing)
    assert reduction.rank() == 36
    assert (mod(x.T*gram)*reduction.solve(mod(x)))[0, 0] == 85
    print('invertible lowering pairing: rank 36 and normalization value 85 != 1 mod 101')


def paired_row_perturbation(model, paired):
    """Check an ordinary saturated graph chart after freeing the reference row."""
    pairs, terms, coordinates = paired
    y = coordinates[:, terms.index((0, 0))]
    H = model.physical(43)
    A, B = H[:, :37], H[:, 37:]
    gram = model.gram[1:37, 1:37]
    C, physical_row = B[1:, :], A[0, 1:]
    x = C*y
    pivot = next(j for j, value in enumerate(x) if value)
    rng = Random(88)
    row = sp.Matrix([[rng.randrange(-3, 4) for _ in x]])
    row[pivot] = 0
    row[pivot] = -(row*x)[0]/x[pivot]
    ell = physical_row/2 + row
    A[0, 1:] = ell
    A[1:, 0] = gram.inv()*ell.T
    gram_retained = model.gram[:37, :37]
    assert gram_retained*A == A.T*gram_retained
    alpha = (ell*x)[0]
    polar = sp.Matrix.vstack(*[(2*f*x).T for f in model.forms])
    assert alpha == 25 and polar*x == 2*alpha*y
    J = alpha*sp.eye(20) + y*ell*C - polar*C
    U1 = A*B*y
    energy = (A[0, :]*U1)[0]*y-polar*U1[1:, :]
    differential = J.row_join(energy)
    state_change = y*ell - polar
    directions = [orbital_square(model, [2, -3, 1, 2], (1, -2, 3)),
                  orbital_square(model, [-1, 4, 2, 3], (-2, 3, 1))]
    rng = Random(64)
    directions.append(sp.Matrix([rng.randrange(-6, 7) for _ in x]))

    def rank(matrix):
        return nmod_mat([[int(v.p)*pow(int(v.q), -1, 101) % 101 for v in r]
                         for r in matrix.tolist()], 101).rank()

    tangent = [terms.index((0, j)) for j, pair in enumerate(pairs) if len(set(pair) & set(pairs[0])) == 1]
    assert rank(C) == 20 and rank(row*C*coordinates[:, tangent]) == 1
    assert rank(J) == 16 and rank(differential) == 17
    for j, direction in enumerate(directions, 1):
        differential = differential.row_join(state_change*direction)
        assert rank(differential) == 17+j
    print('paired ordinary graph after independent reference-row perturbation: alpha=25, '
          'ranks 16, 17, 18, 19, 20; degree-32 paired cut')


def paired_jets(model, paired, seed, prime):
    pairs, terms, coordinates = paired
    y = coordinates[:, terms.index((0, 0))]
    gram = model.gram[1:37, 1:37]
    quad_gram = model.gram[37:, 37:]
    twice_polars = [2*f for f in model.forms]
    pairing = sum((c*f for c, f in zip(quad_gram*y, twice_polars)), sp.zeros(36))
    # The coordinate state pairs only the amplitudes supported on the first virtual plane.
    p = model.physical(seed)[1:, 0]
    pivot = next(i for i, word in enumerate(model.doubles) if all(j % 4 < 2 for j in word))
    p[pivot] = 0
    p[pivot] = -(p.T*pairing*p)[0]/(2*(pairing*p)[pivot])
    assert (p.T*pairing*p)[0] == 0
    hamiltonian = model.physical(seed, lowering=p)
    lowering = hamiltonian[1:, 37:]
    assert hamiltonian[0, 1:37] == p.T*gram
    assert lowering == gram.inv()*sp.Matrix.hstack(*(f*p for f in twice_polars))*quad_gram
    assert (p.T*gram*lowering*y)[0] == 0

    def mod(matrix):
        return np.array([int(v.p)*pow(int(v.q), -1, prime) % prime for v in matrix],
                        dtype=np.int64).reshape(matrix.shape)

    def flint(matrix):
        return nmod_mat((matrix % prime).tolist(), prime)

    def arr(matrix):
        return np.array(matrix.tolist(), dtype=np.int64)

    def pivots(matrix):
        reduced, _ = flint(matrix).rref()
        return [next(i for i, v in enumerate(row) if v) for row in reduced.tolist() if any(row)]

    def kernel(matrix):
        basis, size = flint(matrix).nullspace()
        return arr(basis)[:, :size]

    A, B, y = mod(hamiltonian[:, :37]), mod(hamiltonian[:, 37:]), mod(y).ravel()
    C = B[1:]
    forms = np.stack([mod(f) for f in model.forms])
    x = C @ y % prime
    polar = 2*(forms @ x) % prime
    ell = A[0, 1:]
    scalar_row = ell @ C % prime
    jac_y = (np.outer(y, scalar_row)-polar @ C) % prime
    U0 = B @ y % prime
    AU0 = A @ U0 % prime
    jac_t = ((A[0] @ AU0 % prime)*y-polar @ AU0[1:]) % prime
    jac = np.column_stack((jac_y, jac_t))
    high = [i for i, word in enumerate(model.quads) if sum(j % 4 >= 2 for j in word) >= 3]
    low = [i for i in range(20) if i not in high]
    in_grade_two = [i for i, word in enumerate(model.doubles) if all(j % 4 >= 2 for j in word)]
    out_grade_two = [i for i in low if sum(j % 4 >= 2 for j in model.quads[i]) == 2]
    assert flint(polar[np.ix_(out_grade_two, in_grade_two)]).rank() == 10
    assert len(high) == 5 and not np.any(jac[high]) and flint(jac).rank() == 15
    assert not np.any((forms @ x) @ x % prime)

    tangent_pairs = [i for i, pair in enumerate(pairs) if len(set(pair).intersection(pairs[0])) == 1]
    plucker_tangent = mod(coordinates[:, [terms.index((0, i)) for i in tangent_pairs]])
    scalar_tangent = (scalar_row @ plucker_tangent % prime).reshape(1, -1)
    assert flint(scalar_tangent).rank() == 1
    tangent = np.vstack((np.column_stack((y, plucker_tangent @ kernel(scalar_tangent) % prime)),
                         np.zeros(4, dtype=np.int64)))
    assert flint(tangent).rank() == 4 and not np.any(jac @ tangent % prime)
    # Cutting the radial direction and the three paired directions leaves 17 local coordinates.
    locked = pivots(tangent.T)
    free = [i for i in range(21) if i not in locked]
    solve = [free[i] for i in pivots(jac[:, free])]
    normal = [i for i in free if i not in solve]
    assert len(solve) == 15 and len(normal) == 2
    inverse = arr(flint(jac[np.ix_(low, solve)]).inv())
    basis = np.zeros((21, 2), dtype=np.int64)
    basis[normal] = np.eye(2, dtype=np.int64)
    basis[solve] = -inverse @ jac[np.ix_(low, normal)] % prime
    assert not np.any(jac @ basis % prime)

    def arc(first, second):
        # U=(I-tA)^(-1)By. Compute the residual on a curve through cubic order.
        jets = [np.r_[y, 0], first, second, np.zeros(21, dtype=np.int64)]
        U = [U0]
        for k in range(1, 4):
            coefficient = B @ jets[k][:20] % prime
            for j in range(1, k+1):
                coefficient = (coefficient+jets[j][20]*(A @ U[k-j] % prime)) % prime
            U.append(coefficient)
        scalar = [int(A[0] @ v % prime) for v in U]
        residual = []
        for k in range(4):
            coefficient = sum(scalar[j]*jets[k-j][:20]-(forms @ U[j][1:] % prime) @ U[k-j][1:]
                              for j in range(k+1))
            residual.append(coefficient % prime)
        return scalar[1], residual

    zero = np.zeros(21, dtype=np.int64)
    a, fa = arc(basis[:, 0], zero)
    b, fb = arc(basis[:, 1], zero)
    _, fab = arc((basis[:, 0]+basis[:, 1]) % prime, zero)
    quadratic = np.column_stack((fa[2][high], (fab[2]-fa[2]-fb[2])[high], fb[2][high])) % prime
    assert flint(quadratic).rank() == 2 and (a or b)
    assert np.array_equal(quadratic[:, 0], a*basis[high, 0] % prime)
    assert np.array_equal(quadratic[:, 1], (a*basis[high, 1]+b*basis[high, 0]) % prime)
    assert np.array_equal(quadratic[:, 2], b*basis[high, 1] % prime)
    # Remove the forced quadratic terms in the 15 independent equations before the cubic test.
    line = (b*basis[:, 0]-a*basis[:, 1]) % prime
    a1, preliminary = arc(line, zero)
    assert a1 == 0 and not np.any(preliminary[2][high])
    second = zero.copy()
    second[solve] = -inverse @ preliminary[2][low] % prime
    _, solved = arc(line, second)
    assert not np.any(solved[2])
    assert flint(np.column_stack((quadratic, solved[3][high]))).rank() == 3
    print(f'paired boundary (seed {seed}, mod {prime}): Jacobian 15, quadratic span 2, '
          'independent cubic obstruction, generic transverse length 4')


if __name__ == '__main__':
    model = ExcitationModel(6)
    check_spectrum(model)
    check_invertible_pairing(model)
    paired = paired_quadruple_coordinates(model)
    check_common_line(model, paired)
    for seed, prime in ((43, 101), (59, 103)):
        paired_jets(model, paired, seed, prime)
    state, mixed, support = (check_boundary_slice(model, k) for k in ('state', 'mixed', 'support'))
    paired_row_perturbation(model, paired)
    lost = state + 2*mixed + support + 32
    block = 12_558_592
    assert lost == 1292 and block-lost == 12_557_300
    print(f'physical degree upper bound: {block} - {lost} = {block-lost}')
