"""Exact six-orbital RCCD zero-fiber and degree-bound certificates."""
from itertools import combinations, combinations_with_replacement
from math import prod
from random import Random

from flint import nmod_mat
import sympy as sp

from fock import ExcitationModel
from hyperplane import hyperplane_point
from six_partial_transpose import partial_transpose_degree


def monomials(n, degree):
    return list(combinations_with_replacement(range(n), degree))


def macaulay_rank(quadrics, n, degree):
    """Rank of the degree-d part of the sliced homogeneous ideal over F_101."""
    target = {word: i for i, word in enumerate(monomials(n, degree))}
    rows = []
    for multiplier in monomials(n, degree - 2):
        for quadric in quadrics:
            row = [0] * len(target)
            for (i, j), coefficient in quadric.items():
                word = tuple(sorted((*multiplier, i, j)))
                row[target[word]] = coefficient
            rows.append(row)
    return nmod_mat(rows, 101).rank(), len(target)


def check_rank_strata(model):
    # A and C are the two same-occupied sectors. B contains all ordered mixed words.
    diag = [model.doubles.index((i, i)) for i in range(4)]
    mixed = [model.doubles.index((i, 4 + j)) for i in range(4) for j in range(4)]
    last = [model.doubles.index((4 + i, 4 + j)) for i, j in monomials(4, 2)]
    sizes = [9, 8, 8, 7, 8]
    degrees = [4, 4, 5, 4, 5]
    for r, (n, degree) in enumerate(zip(sizes, degrees)):
        linear = sp.Matrix([[sum(2 * f[i, j] for i in diag[:r]) for j in last]
                            for f in model.forms])
        linear_rank = linear.rank()
        assert linear_rank == [0, 6, 8, 10, 10][r]
        rng = Random(100 + r if r < 4 else 0)
        if r < 4:
            section = sp.eye(n).col_join(sp.Matrix(16 - n, n, lambda i, j: rng.randrange(-2, 3)))
        else:
            section = sp.Matrix(16, n, lambda i, j: rng.randrange(-5, 6))
        assert section.rank() == n
        restricted = [section.T * f.extract(mixed, mixed) * section for f in model.forms]
        quadrics = []
        for relation in linear.T.nullspace():
            form = sum((c * f for c, f in zip(relation, restricted) if c), sp.zeros(n))
            coefficients = {}
            for i, j in monomials(n, 2):
                val = form[i, j] * (1 if i == j else 2)
                residue = int(val.p) * pow(int(val.q), -1, 101) % 101
                if residue:
                    coefficients[i, j] = residue
            quadrics.append(coefficients)
        rank, columns = macaulay_rank(quadrics, n, degree)
        assert rank == columns, (r, n, degree, rank, columns)
        bound = r * (9 - r) // 2 + 10 - linear_rank + 16 - n
        print(f'rank A={r}: rank L={linear_rank}, degree-{degree} rank={rank}/{columns}, '
              f'stratum dimension <= {bound}')


def bilinear(form, p, q):
    return (p.T * form * q)[0]


def sectional_equation(A, M, C, p, q):
    a = bilinear
    return (2 * (a(A, p, p) * a(C, q, q) + a(A, q, q) * a(C, p, p)
                 - 2 * a(A, p, q) * a(C, p, q))
            - a(M, p, p) * a(M, q, q) + a(M, p, q) * a(M, q, p))


def check_plane_coordinates():
    model = ExcitationModel(4)
    x = sp.Matrix(sp.symbols('x:10'))
    A, B, C = (sp.zeros(2) for _ in range(3))
    for coeff, (i, j) in zip(x, model.doubles):
        if i < 2 <= j:
            B[i, j - 2] = coeff
        else:
            form = A if j < 2 else C
            i, j = i % 2, j % 2
            form[i, j] = form[j, i] = coeff if i == j else coeff / 2
    M = ((B + B.T) + sp.sqrt(-3) * (B - B.T)) / 2
    p, q = sp.eye(2)[:, 0], sp.eye(2)[:, 1]
    assert sp.expand(sectional_equation(A, M, C, p, q) - 2 * bilinear(model.forms[0], x, x)) == 0


def check_rank_three_chart():
    # Witt coordinates for A and M(-,e4)=e1*, M(e4,-)=0.
    A = sp.zeros(4)
    A[0, 1] = A[1, 0] = A[2, 2] = 1
    N = sp.Matrix(3, 3, sp.symbols('n:9'))
    M = N.row_join(sp.eye(3)[:, 0]).col_join(sp.zeros(1, 4))
    C = sp.zeros(4)
    for (i, j), entry in zip(monomials(4, 2), sp.symbols('c:10')):
        C[i, j] = C[j, i] = entry
    p = sp.Matrix(sp.symbols('p:4'))
    q = sp.Matrix(sp.symbols('q:4'))
    eqs = sp.Poly(sectional_equation(A, M, C, p, q), *p, *q)
    transverse, on_support = [], []
    for exponent, coefficient in eqs.terms():
        (transverse if exponent[3] + exponent[7] else on_support).append(coefficient)
    unknowns = list(N) + list(C[:, 3])
    solution, = sp.linsolve(transverse, unknowns)
    substitutions = dict(zip(unknowns, solution))
    free = {N[0, j] for j in range(3)} | {C[0, 3], C[2, 3]}
    assert set().union(*(v.free_symbols for v in solution)) == free
    top = [C[i, j] for i, j in monomials(3, 2)]
    rest, = sp.linsolve([f.subs(substitutions) for f in on_support], top)
    assert set(top).isdisjoint(set().union(*(v.free_symbols for v in rest)))
    M = M.subs(substitutions)
    C = C.subs(substitutions).subs(dict(zip(top, rest)))
    a, b, c = M[0, :3]
    d, h = C[0, 3], C[2, 3]
    assert M == sp.Matrix([[a, b, c, 1], [4*d, 0, 4*h, 0], [0, -8*h, 4*d, 0], [0, 0, 0, 0]])
    assert C == sp.Matrix([[2*d*a, d*b, d*c+h*a, d], [d*b, 16*h**2, h*(b-8*d), 0],
                           [d*c+h*a, h*(b-8*d), 4*d**2+2*h*c, h], [d, 0, h, 0]]).applyfunc(sp.expand)
    z = sp.Symbol('z')
    assert sp.expand((A + z*(M + M.T)/2 + z**2*C).det()) == 0
    assert sp.expand((M - M.T).det()) == 144*h**2
    print('two-plane Fock identity and five-parameter rank-three chart verified')
    point = dict(zip((a, b, c, d, h), (1, 2, 3, 1, 1)))
    return A, M.subs(point), C.subs(point)


def check_smooth_components(rank_three):
    basis = [sp.eye(4)[:, i] for i in range(4)]
    pairs = list(combinations(range(4), 2))
    planes = [(basis[i], basis[j]) for i, j in pairs]
    for i in range(4):
        others = [j for j in range(4) if i != j]
        planes.extend((basis[i], basis[j]+basis[k]) for j, k in combinations(others, 2))
    planes.extend([(basis[0]+basis[2], basis[1]+basis[3]),
                   (basis[0]+basis[1], basis[2]+basis[3])])
    plucker = [[p[i]*q[j] - p[j]*q[i] for i, j in pairs] for p, q in planes]
    assert sp.Matrix([[w[i]*w[j] for i, j in monomials(6, 2)] for w in plucker]).rank() == 20

    def values(A, M, C):
        return sp.Matrix([sectional_equation(A, M, C, p, q) for p, q in planes])

    zero = sp.zeros(4)
    full = [u*v.T for u in basis for v in basis]
    sym = [basis[i]*basis[j].T + (basis[j]*basis[i].T if i != j else zero)
           for i, j in monomials(4, 2)]

    def jacobian_rank(A, M, C):
        assert values(A, M, C) == sp.zeros(20, 1)
        square = values(zero, M, zero)
        columns = [values(k, zero, C) for k in sym]
        columns += [values(zero, M+k, zero) - square - values(zero, k, zero) for k in full]
        columns += [values(A, zero, k) for k in sym]
        return sp.Matrix.hstack(*columns).rank()

    A = sp.Matrix([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])
    L = sp.Matrix([1, 2, 3, 4]) * sp.Matrix([[2, -1, 1, 3]])
    partial_transpose = sp.Matrix(4, 4, lambda i, j: L[2*(i//2)+j%2, 2*(j//2)+i%2])
    system = sp.Matrix.hstack(*(values(A, zero, k) for k in sym))
    for M in (L, partial_transpose):
        coeffs, _ = system.gauss_jordan_solve(-values(zero, M, zero))
        C = sum((c*k for c, k in zip(coeffs, sym)), zero)
        assert jacobian_rank(A, M, C) == 18
    A, M, C = rank_three
    assert jacobian_rank(A, M, C) == jacobian_rank(A, M.T, C) == 20
    print('Jacobian ranks on the two rank-four and two exceptional components: 18,18,20,20')


def check_hyperplane(model):
    jac = hyperplane_point()
    assert jac.rank() == 17
    for v in jac.nullspace():
        second = sp.Matrix([bilinear(f, v, v) for f in model.forms])
        if jac.row_join(second).rank() == 18:
            print('hyperplane component: quadratic obstruction raises rank from 17 to 18')
            return
    raise AssertionError('missing transverse quadratic obstruction')


def paired_quadruple_coordinates(model):
    """Map products of virtual Plücker coordinates to the quadruple word basis."""
    pairs = list(combinations(range(2, 6), 2))
    terms = monomials(6, 2)
    paired = sp.zeros(len(model.dets), len(terms))
    for col, (i, j) in enumerate(terms):
        for left, right in {(i, j), (j, i)}:
            modes = [2*k for k in pairs[left]] + [2*k+1 for k in pairs[right]]
            determinant = sum(1 << k for k in modes)
            sign = (-1)**sum(a > b for a, b in combinations(modes, 2))
            paired[model.dets.index(determinant), col] += sign
    coordinates = model.dual[37:, :]*paired
    w = sp.symbols('w:6')
    squares = sp.Matrix([w[i]*w[j] for i, j in terms])
    plucker = w[0]*w[5] - w[1]*w[4] + w[2]*w[3]
    residual = (model.basis[:, 37:]*coordinates - paired)*squares
    assert all(sp.rem(v, plucker, *w) == 0 for v in residual)
    return pairs, terms, coordinates


def check_physical_infinity(model):
    _, terms, coordinates = paired_quadruple_coordinates(model)
    w = sp.symbols('w:6')
    squares = sp.Matrix([w[i]*w[j] for i, j in terms])
    plucker = w[0]*w[5] - w[1]*w[4] + w[2]*w[3]

    # Columns of the adjoint lowering action on the coordinate paired state.
    y = coordinates[:, 0]
    gram = model.gram[1:37, 1:37]
    output_gram = model.gram[37:, 37:]
    overlap = sum((2*c*f for c, f in zip(output_gram*y, model.forms)), sp.zeros(36))
    columns = gram.inv()*overlap
    for f, entry in zip(model.forms, y):
        assert columns.T*f*columns == entry*(overlap + overlap.T)/4

    hamiltonian = model.physical(43)
    ell = hamiltonian[0, 1:37]
    lowering = hamiltonian[1:, 37:]
    quadratic = (ell*lowering*coordinates*squares)[0]
    pencil = sp.hessian(quadratic, w) + sp.Symbol('z')*sp.hessian(plucker, w)
    discriminant = sp.Poly(pencil.det(method='domain-ge'), sp.Symbol('z'))
    assert discriminant.degree() == 6 and discriminant.gcd(discriminant.diff()).degree() == 0
    print('physical energy infinity: paired-state identity on all 36 lowering amplitudes; '
          'squarefree degree-six discriminant, smooth (2,2) threefold of Veronese degree 32')


def check_degrees():
    # X is the class of O(1) in K-theory; t is its first Chern class.
    X, t = sp.symbols('X t')
    exterior_square = 6 - 4*X + X**2
    E = 3*(10 - 4*X) + exterior_square
    F = ((exterior_square**2 + exterior_square.subs(X, X**2))/2).expand()

    def chern(K):
        return prod((1 + i*t)**power for (i,), power in sp.Poly(K, X).terms())

    segre = sp.series(1/chern(E), t, 0, 4).removeO().expand()
    chern_F = sp.series(chern(F), t, 0, 4).removeO().expand()
    degree_H = sum(2**(6-i)*chern_F.coeff(t, i)*segre.coeff(t, 3-i) for i in range(4))
    degree_I = 20 * sp.binomial(6, 3)
    assert (degree_H, degree_I) == (6752, 400)
    degree_II = partial_transpose_degree()
    a = 2**19 - 2*degree_H - degree_I - degree_II
    b = a**2 // 2**18
    dense = 2**19 - 1 + a + 17*b
    block = 2**19 + a + 16*b
    assert (a, b, dense, block) == (481920, 885951, 16067374, 15181424)
    print(f'degrees H={degree_H}, I={degree_I}, II={degree_II}; g19={a}; upper bounds g20={b}, '
          f'dense={dense}, block/physical={block}')


if __name__ == '__main__':
    six = ExcitationModel(6)
    check_rank_strata(six)
    check_plane_coordinates()
    check_smooth_components(check_rank_three_chart())
    check_hyperplane(six)
    check_physical_infinity(six)
    check_degrees()
