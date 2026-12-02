"""Exact block ranks and characteristic-polynomial test for singular six-orbital lowering."""
from itertools import combinations, combinations_with_replacement
from math import prod
from random import Random

import sympy as sp

from fock import ExcitationModel
from six_fiber import paired_quadruple_coordinates


def obstruction(a, b, c, d, e):
    return d**2-a*b*d+a**2*e+c*b**2-4*c*e


def check_spectrum(model):
    eye = sp.eye(36)
    def amplitude(i, j):
        return eye[:, model.doubles.index(tuple(sorted((i, j))))]

    symmetric = list(combinations_with_replacement(range(4), 2))
    wedge = list(combinations(range(4), 2))
    A = sp.Matrix.hstack(*(amplitude(i, j) for i, j in symmetric))
    S = sp.Matrix.hstack(*((amplitude(i, j+4)+amplitude(j, i+4))/2 for i, j in symmetric))
    Z = sp.Matrix.hstack(*(amplitude(i+4, j+4) for i, j in symmetric))
    K = sp.Matrix.hstack(*((amplitude(i, j+4)-amplitude(j, i+4))/2 for i, j in wedge))
    change = sp.Matrix.hstack(A, S, Z, K)
    assert change.rank() == 36
    entries = list(combinations_with_replacement(range(6), 2))
    blocks, exterior = [], []
    for form in model.forms:
        B, M = 2*A.T*form*Z, 2*K.T*form*K
        assert B.is_symmetric() and M.is_symmetric()
        expected = sp.diag(sp.zeros(10), -B/2, sp.zeros(10), M)
        expected[:10, 20:30] = expected[20:30, :10] = B
        assert change.T*(2*form)*change == expected
        assert M[0, 5] - M[1, 4] + M[2, 3] == 0
        blocks.append(B)
        exterior.append(sp.Matrix([M[i, j] for i, j in entries]))
    image = sp.Matrix.hstack(*exterior)
    assert image.rank() == 20

    # Complementary bivectors pair with signs +,-,+ under wedge product.
    J = sp.zeros(6)
    basis = sp.zeros(6)
    for i, sign in enumerate((1, -1, 1)):
        j = 5-i
        J[i, j] = J[j, i] = sign
        basis[i, 2*i] = basis[i, 2*i+1] = 1
        basis[j, 2*i] = sign
        basis[j, 2*i+1] = -sign
    roots = list(sp.symbols('r:5'))
    roots.append(-sum(roots))
    M = J*basis*sp.diag(*roots)*basis.inv()
    weights = image.gauss_jordan_solve(sp.Matrix([M[i,j] for i,j in entries]))[0]
    B = sum((v*f for v,f in zip(weights, blocks)), sp.zeros(10))
    triples = sp.prod(roots[0]+roots[i]+roots[j] for i,j in combinations(range(1,6), 2))
    assert sp.expand(B.det(method='domain-ge')-sp.Rational(2**14, 3**10)*triples) == 0

    # Compare the coefficient formula to the ten-factor product identically over Z.
    ring, *spectrum = sp.polys.rings.ring('r1,r2,r3,r4,r5', sp.ZZ)
    spectrum.append(-sum(spectrum))
    chi = [ring.one]
    for root in spectrum:
        chi = [a-root*b for a,b in zip([*chi, ring.zero], [ring.zero, *chi])]
    assert chi[1] == 0
    assert obstruction(*chi[2:]) == -prod(spectrum[0]+spectrum[i]+spectrum[j]
                                            for i,j in combinations(range(1, 6), 2))

    # Independent Fock coordinates, including non-diagonal and rank-deficient pairings.
    rng = Random(6102)
    for coeffs in ([1]+[0]*19, [rng.randint(-3, 3) for _ in blocks], [rng.randint(-7, 7) for _ in blocks]):
        B = sum((v*f for v,f in zip(coeffs, blocks)), sp.zeros(10))
        data = image*sp.Matrix(coeffs)
        M = sp.zeros(6)
        for v, (i,j) in zip(data, entries):
            M[i,j] = M[j,i] = v
        chi = (J*M).charpoly().all_coeffs()
        assert chi[1] == 0 and 3**10*B.det() == -2**14*obstruction(*chi[2:])
    print('lowering spectrum: all 20 Fock forms split into blocks 10+10+10+6; '
          'symbolic triple-sum determinant and degree-6 / degree-10 singularity test verified')


def check_common_line(model, paired):
    """Reconstruct the full-support common-line equations in 18 effective lowering variables."""
    pairs, terms, coordinates = paired
    common = [j for j, pair in enumerate(pairs) if pairs[0][0] in pair]
    y = sum((coordinates[:, terms.index((j,j))] for j in common), sp.zeros(20, 1))
    gram = model.gram[1:37, 1:37]
    pairing = sum((2*c*f for c,f in zip(model.gram[37:,37:]*y, model.forms)), sp.zeros(36))
    lowering = gram.inv()*pairing
    independent = lowering.rref()[1]
    assert len(independent) == 18
    section = sp.eye(36)[:, independent]
    effective = lowering*section
    alpha = section.T*pairing*section

    s1, s2, s3, e, n, r = sp.symbols('s1 s2 s3 e n r')
    b, d, u, v = (sp.Matrix(sp.symbols(f'{letter}:3')) for letter in 'bduv')
    z = sp.Matrix([s1, *b, e, s2, u[0], s3, u[1], u[2], *v, n, *d, r])
    beta = -2*s1*r+n*s2-2*e*s3
    D = (b*d.T+d*b.T)/2-((u+v)*(u+v).T+3*(u-v)*(u-v).T)/4
    tau = sp.trace(D)
    assert sp.expand((z.T*alpha*z)[0]-4*(tau+beta)) == 0
    normal = [4*e*r-n**2, *(2*r*b+2*e*d-n*(u+v))]
    normal += [(D-(beta+2*tau)*sp.eye(3))[i,j] for i,j in combinations_with_replacement(range(3),2)]
    original = [(z.T*(yi*alpha-effective.T*f*effective)*z)[0] for yi,f in zip(y, model.forms)]
    monomials = [zi*zj for zi,zj in combinations_with_replacement(z,2)]
    def coeffs(equations):
        return sp.Matrix([[p.coeff_monomial(m) for m in monomials] for eq in equations
                          for p in [sp.Poly(eq, *z)]])
    basis = coeffs(normal)
    actual = coeffs(original)
    assert basis.rank() == actual.rank() == basis.col_join(actual).rank() == 10
    print('common virtual line: rank 18, all 20 original quadrics span the 10 normal-form '
          'equations; every common-line rank-three boundary point has alpha=0')


if __name__ == '__main__':
    model = ExcitationModel(6)
    check_spectrum(model)
    check_common_line(model, paired_quadruple_coordinates(model))
