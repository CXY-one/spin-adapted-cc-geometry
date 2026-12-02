"""Degree of the six-orbital partial-transpose component, by equivariant integration."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, prod

import sympy as sp



def segre_series(weights, degree):
    coefficients = [1] + [0]*degree
    for weight in weights:
        for i in range(1, degree + 1):
            coefficients[i] -= weight*coefficients[i - 1]
    return coefficients


def localized_degree(occupied, virtual):
    """Return the divisor integral on the base and both smooth-center corrections."""
    totals = [Fraction(0) for _ in range(3)]
    for a, b in product(range(2), repeat=2):
        tangent_a = occupied[1-a] - occupied[a]
        tangent_b = occupied[1-b] - occupied[b]
        # At a repeated root the secant of the conic becomes its tangent.
        secant = [2*occupied[a], 2*occupied[b] if a != b else sum(occupied)]
        for plane in combinations(range(4), 2):
            outside = [k for k in range(4) if k not in plane]
            plane_tangent = [virtual[k]-virtual[i] for i in plane for k in outside]
            kernel_weights = [o+virtual[i]+virtual[j] for o in secant
                              for i, j in combinations_with_replacement(plane, 2)]
            kernel_segre = segre_series(kernel_weights, 12)
            output_weight = 2*(sum(occupied) + sum(virtual[i] for i in plane))
            # Push forward the full divisor class 2h + c1((det U)^2 (det K)^2).
            coefficients = [(-1)**i * (2*kernel_segre[12-i] +
                            (output_weight*kernel_segre[11-i] if i < 12 else 0))
                            for i in range(13)]

            def taylor(y, k):
                return sum(comb(n, k)*coefficients[n]*y**(n-k) for n in range(k, 13))

            def exceptional(y, normal_weights):
                codim = len(normal_weights)
                segre = segre_series(normal_weights, 12-codim)
                return sum((-1)**(k-1)*taylor(y, k)*segre[k-codim]
                           for k in range(codim, 13))

            for i, j in product(range(4), repeat=2):
                y = occupied[a]+occupied[b]+virtual[i]+virtual[j]
                left = [v-virtual[i] for k, v in enumerate(virtual) if k != i]
                right = [v-virtual[j] for k, v in enumerate(virtual) if k != j]
                totals[0] += Fraction(taylor(y, 0), prod([tangent_a, tangent_b, *plane_tangent, *left, *right]))
                if a != b or i not in plane or j not in plane:
                    continue
                along_i = sum(virtual[k] for k in plane if k != i) - virtual[i]
                along_j = sum(virtual[k] for k in plane if k != j) - virtual[j]
                normal_i = [virtual[k]-virtual[i] for k in outside]
                normal_j = [virtual[k]-virtual[j] for k in outside]
                normal_center = [tangent_a, *normal_i, *normal_j]
                totals[1] += Fraction(exceptional(y, normal_center),
                                      prod([tangent_a, *plane_tangent, along_i, along_j]))
                if i != j:
                    continue
                kernel = [tangent_a, *normal_i]
                for index, pivot in enumerate(kernel):
                    normal = [pivot, along_i, *[v-pivot for v in normal_i]]
                    tangent = [tangent_a, *plane_tangent, along_i,
                               *[v-pivot for k, v in enumerate(kernel) if k != index]]
                    totals[2] += Fraction(exceptional(y+pivot, normal), prod(tangent))
    return tuple(totals)


def check_ordering():
    """Exactly two occupied evaluations have rank two at a generic point of II."""
    a, b, z, t = sp.symbols('a b z t')
    A = sp.Matrix([[0, 0, 0, 1], [0, 0, -1, 0], [0, -1, 0, 0], [1, 0, 0, 0]])
    M = sp.Matrix([[a, 0, 0, 0], [0, 0, b, 0], [0, a, 0, 0], [0, 0, 0, b]])
    C = -sp.Matrix([[a*(a+b), 0, 0, a*b], [0, 0, a*b, 0],
                    [0, a*b, 0, 0], [a*b, 0, 0, b*(a+b)]])/4
    pencil = z**2*A + z*t*(M+M.T)/2 + t**2*C
    p = sp.Matrix(sp.symbols('p:4'))
    q = sp.Matrix(sp.symbols('q:4'))
    def apply(matrix, x, y):
        return (x.T*matrix*y)[0]
    pure = apply(A, p, p)*apply(C, q, q) + apply(A, q, q)*apply(C, p, p) - 2*apply(A, p, q)*apply(C, p, q)
    mixed = apply(M, p, p)*apply(M, q, q) - apply(M, p, q)*apply(M, q, p)
    assert sp.expand(2*pure - mixed) == 0
    u, v = a/2, b/2
    transformed = 2*u*v*A + (u+v)*(M+M.T)/2 + 2*C + (u-v)*(M-M.T)/2
    expected_mixed = sp.zeros(4)
    expected_mixed[2, 1] = (a-b)**2/2
    assert (transformed - expected_mixed).applyfunc(sp.expand) == sp.zeros(4)
    assert sp.expand(pencil[1, 2] + (2*z-a*t)*(2*z-b*t)/4) == 0
    outer = pencil.extract([0, 3], [0, 3])
    assert sp.factor(outer.det().subs({z:a/2, t:1})) == -a*(a-b)**3/16
    assert sp.factor(outer.det().subs({z:b/2, t:1})) == b*(a-b)**3/16
    assert sp.expand(outer[0, 0] - a*t*(z-t*(a+b)/4)) == 0
    assert sp.factor(outer[0, 1].subs({z:(a+b)/4, t:1})) == (a-b)**2/16


def partial_transpose_degree():
    check_ordering()
    expected = (365120, -217056, -91136)
    for occupied, virtual in (([1, 32], [2, 4, 8, 16]), ([-17, 19], [1, 5, 12, 21]),
                              ([2, 43], [-11, 3, 9, 17])):
        assert localized_degree(occupied, virtual) == expected
    assert sum(expected) == 2*28464
    print('ordered incidence: 365120 - 217056 - 91136 = 56928; degree II = 28464')
    return 28464


if __name__ == '__main__':
    partial_transpose_degree()
