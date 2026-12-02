"""Verify transverse cuts in state and support coordinates on the six-orbital boundary."""
from itertools import product
from pathlib import Path
from random import Random

from flint import nmod_poly
import sympy as sp

from fock import ExcitationModel


PRIME = 101
CERTIFICATES = Path(__file__).resolve().parents[1] / 'verification'


def orbital_square(model, v, occupied_coefficients, derivative=False):
    """Binary occupied form on a single virtual vector, or its derivative towards e_4."""
    result = []
    for i, j in model.doubles:
        occ_i, a = divmod(i, 4)
        occ_j, b = divmod(j, 4)
        scale = occupied_coefficients[occ_i+occ_j] * (2 if occ_i == occ_j and i != j else 1)
        factor = (int(a == 3)*v[b]+v[a]*int(b == 3)) if derivative else v[a]*v[b]
        result.append(scale*factor)
    return sp.Matrix(result)


def support_embedding(small, big):
    """Transfer quadruples to the graph hyperplane spanned by e_i+t_i e_4."""
    t = sp.symbols('t:3')
    transfer = sp.zeros(20, 6)
    for column, word in enumerate(small.quads):
        choices = [[(4*i+a, 1), (4*i+3, t[a])] for i, a in (divmod(j, 3) for j in word)]
        for sequence in product(*choices):
            states = big.state(tuple(j for j, _ in sequence))
            vector = sp.Matrix([states.get(d, 0) for d in big.dets])
            transfer[:, column] += sp.prod(w for _, w in sequence)*(big.dual[37:, :]*vector)
    internal = [j for j, word in enumerate(big.quads) if all(v % 4 < 3 for v in word)]
    transfer = transfer.applyfunc(sp.expand)
    assert transfer[internal, :] == sp.eye(6)
    return t, transfer, internal


def check_boundary_slice(big, kind):
    prime = PRIME
    suffix = {'state': '', 'mixed': '_mixed', 'support': '_support'}[kind]
    expected = {'state': 640, 'mixed': 272, 'support': 76}[kind]
    with (CERTIFICATES / f'physical_boundary{suffix}_mod101.txt').open(encoding='ascii') as file:
        modulus, *coordinates = [nmod_poly(list(map(int, line.split())), prime) for line in file]
    assert modulus.degree() == expected and modulus.gcd(modulus.derivative()).degree() == 0
    assert len(coordinates) == 9 and all(c.degree() < modulus.degree() for c in coordinates)
    z = nmod_poly([0, 1], prime)
    separating_indices = {'state': list(range(9)), 'mixed': [*range(7), 8], 'support': [8]}[kind]
    assert sum(i*coordinates[j] for i, j in enumerate(separating_indices, 1)) % modulus == z
    small = ExcitationModel(5)
    parameters, transfer, internal = support_embedding(small, big)
    t = coordinates[6:]
    zero = nmod_poly([], prime)

    def residue(q):
        q = sp.Rational(q)
        return int(q.p)*pow(int(q.q), -1, prime) % prime

    def times(a, b):
        return (a*b) % modulus

    def dot(a, b):
        return sum((times(u, v) for u, v in zip(a, b) if u and v), zero) % modulus

    def act(matrix, vector):
        return [dot(row, vector) for row in matrix]

    def evaluate(expr):
        value = zero
        for exponents, coeff in sp.Poly(expr, *parameters).terms():
            term = residue(coeff)
            for index, exp in enumerate(exponents):
                for _ in range(exp):
                    term = times(term, t[index])
            value = (value+term) % modulus
        return value

    def mat(m):
        return [list(map(residue, row)) for row in m.tolist()]

    def transpose(rows):
        return list(zip(*rows))

    def rank_unit(rows, factor):
        """Row rank where each pivot is required to be a unit over this finite algebra."""
        a = [[v % factor for v in row] for row in rows]
        pivot_row = 0
        for col in range(len(a[0])):
            for candidate in range(pivot_row, len(a)):
                value = a[candidate][col]
                if value and value.gcd(factor).degree() == 0:
                    break
            else:
                continue
            a[pivot_row], a[candidate] = a[candidate], a[pivot_row]
            _, inv, _ = value.xgcd(factor)
            pivot = [(v*inv) % factor for v in a[pivot_row][col:]]
            for i in range(pivot_row+1, len(a)):
                v = a[i][col]
                if v:
                    a[i][col:] = [(u-v*w) % factor for u, w in zip(a[i][col:], pivot)]
            pivot_row += 1
            if pivot_row == len(a):
                break
        return pivot_row

    factors = modulus.factor()[1]
    assert all(exponent == 1 for _, exponent in factors)

    def check_rank(rows, target):
        assert all(rank_unit(rows, factor) == target for factor, _ in factors)

    transfer_rows = [[evaluate(v) for v in row] for row in transfer.tolist()]
    y = act(transfer_rows, coordinates[:6])
    H = big.physical(43)
    A = H[:, :37]
    C = mat(H[1:, 37:])
    ell = mat(H[0, 1:37])[0]
    cuts_rng = Random(82)
    cuts = [[cuts_rng.randrange(-4, 5) for _ in y] for _ in range(2)]
    x = act(C, y)
    gradient = [[(2*v) % modulus for v in act(mat(f), x)] for f in big.forms]
    assert dot(ell, x) == 1
    assert all(dot(g, x) == 2*v for g, v in zip(gradient, y))
    # Each rank-one perturbation is supported on T when v is in T, or vanishes when its state cut is zero.
    is_support_cut = (kind == 'support', kind != 'state')
    vectors = [[1, 0, 0, 0] if is_support_cut[0] else [2, -3, 1, 2],
               [0, 1, 0, 0] if is_support_cut[1] else [-1, 4, 2, 3]]
    for use_support, v, state_value in zip(is_support_cut, vectors, act(cuts, y)):
        support_value = v[3]-dot(v[:3], t)
        active, other = (support_value, state_value) if use_support else (state_value, support_value)
        assert not active and other.gcd(modulus).degree() == 0

    # Jacobian of the nine cut equations in the six fiber and three hyperplane coordinates.
    columns = transpose(transfer_rows)
    for v in parameters:
        differentiated = [[evaluate(q) for q in row] for row in transfer.diff(v).tolist()]
        columns.append(act(differentiated, coordinates[:6]))
    lowering_columns = transpose(C)
    alpha_row = [dot(ell, column) for column in lowering_columns]
    full_y_jac = [[((i == j) + y[i]*alpha_row[j] - dot(g, column)) % modulus
                   for j, column in enumerate(lowering_columns)] for i, g in enumerate(gradient)]
    cut_jac = []
    for j, column in enumerate(columns):
        # At alpha=1, d(Q-y) = y*d(alpha) - dF0.
        derivative = dot(ell, act(C, column))
        vector = [(y[i]*derivative-dot(full_y_jac[i], column)) % modulus for i in internal]
        cut_rows = act(cuts, column)
        for k, (use_support, v) in enumerate(zip(is_support_cut, vectors)):
            if use_support:
                cut_rows[k] = zero-v[j-6] if j >= 6 else zero
        cut_jac.append(vector+[derivative, *cut_rows])
    check_rank(transpose(cut_jac), 9)

    dx = act(mat(A[1:, 1:]), x)
    d_alpha = (dot(ell, dx)+residue(A[0, 0])) % modulus
    energy_column = [(v*d_alpha-dot(g, dx)) % modulus for v, g in zip(y, gradient)]
    occupied = [(1, -2, 3), (-2, 3, 1)]
    directions = [[residue(e) for e in orbital_square(big, v, k, derivative=use_support)]
                  for v, k, use_support in zip(vectors, occupied, is_support_cut)]
    extra = [[(v*dot(ell, w)-dot(g, w)) % modulus for v, g in zip(y, gradient)] for w in directions]
    check_rank([row+[energy, a, b] for row, energy, a, b in zip(full_y_jac, energy_column, *extra)], 20)
    print(f'physical three-virtual boundary ({kind} cut): {expected} distinct mod-101 points, '
          'rank 9 on the cut and rank 20 with the structured perturbation')
    return modulus.degree()


if __name__ == '__main__':
    big = ExcitationModel(6)
    for kind in ('state', 'mixed', 'support'):
        check_boundary_slice(big, kind)
