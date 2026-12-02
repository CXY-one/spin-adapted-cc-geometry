"""Sectional genus and codimension-one scheme checks for the six-orbital graph degree."""
from itertools import combinations, combinations_with_replacement

import sympy as sp

from six_partial_transpose import resolved_integrals


def evaluate_charts():
    from six_fiber import sectional_equation

    e = [sp.eye(4)[:, i] for i in range(4)]
    planes = [(e[i],e[j]) for i,j in combinations(range(4),2)]
    for i in range(4):
        planes.extend((e[i],e[j]+e[k]) for j,k in combinations([m for m in range(4) if m != i],2))
    planes.extend([(e[0]+e[2],e[1]+e[3]),(e[0]+e[1],e[2]+e[3])])
    zero = sp.zeros(4)
    full = [p*q.T for p in e for q in e]
    sym = [e[i]*e[j].T + (e[j]*e[i].T if i != j else zero)
           for i,j in combinations_with_replacement(range(4),2)]

    def values(A,M,C):
        return sp.Matrix([sectional_equation(A,M,C,p,q) for p,q in planes])

    A = sp.Matrix([[0,0,0,1],[0,0,-1,0],[0,-1,0,0],[1,0,0,0]])
    linear = sp.Matrix.hstack(*(values(A,zero,k) for k in sym))

    def jacobian(M):
        coeffs, _ = linear.gauss_jordan_solve(-values(zero,M,zero))
        C = sum((x*k for x,k in zip(coeffs,sym)),zero)
        square = values(zero,M,zero)
        return sp.Matrix.hstack(*(values(k,zero,C) for k in sym),
                                *(values(zero,M+k,zero)-square-values(zero,k,zero) for k in full),
                                linear).applyfunc(sp.expand)

    z = sp.Symbol('z')
    for twisted in (False, True):
        def chart(relative):
            L = sp.Matrix([1,0,0,1])*sp.Matrix([list(relative)])
            if twisted:
                L = sp.Matrix(4,4,lambda i,j:L[2*(i//2)+j%2,2*(j//2)+i%2])
            return jacobian(L)

        J = chart([z,0,0,1])
        minors = []
        for point in (0, 2, sp.I):
            sample = J.subs(z,point).applyfunc(sp.expand)
            cols = list(sample.rref()[1]); rows = list(sample[:,cols].T.rref()[1])
            assert len(cols) == 18
            minors.append(J.extract(rows,cols).det(method='domain-ge'))
        gcd = sp.Poly(sp.gcd_list(minors),z)
        assert gcd.sqf_part().monic().as_expr() == z-1
        assert chart([1,1,0,1]).rank() == 18
    print('invertible pure chart: rank 18 on unequal eigenvalues, the Jordan orbit and rank-one factors')


def hyperplane_pencil():
    """One projective test line for failure of either linear elimination and for the residual divisor."""
    t = sp.Symbol('t')
    B = sp.Matrix([[1,2,3],[-1,4,-2],[1,2,4]]) + t*sp.Matrix([[0,1,-4],[2,-1,0],[3,1,2]])
    identity = sp.eye(3)
    basis = [identity[:,i] for i in range(3)]
    indices = list(combinations_with_replacement(range(3),2))
    sym = [basis[i]*basis[j].T + (basis[j]*basis[i].T if i != j else sp.zeros(3)) for i,j in indices]
    planes = [(basis[i],basis[j]) for i,j in combinations(range(3),2)]
    planes.extend((basis[i],basis[j]+basis[k]) for i,j,k in ((0,1,2),(1,0,2),(2,0,1)))

    def pair(p,M,q):
        return (p.T*M*q)[0]

    system = sp.Matrix([[2*(p.dot(p)*pair(q,k,q)+q.dot(q)*pair(p,k,p)-2*p.dot(q)*pair(p,k,q))
                         for k in sym] for p,q in planes])
    rhs = sp.Matrix([pair(p,B,p)*pair(q,B,q)-pair(p,B,q)*pair(q,B,p) for p,q in planes])
    D = sum((c*k for c,k in zip(system.inv()*rhs,sym)),sp.zeros(3)).applyfunc(sp.expand)

    # Eight independent sectional coefficient rows, acting on the off-block columns v,w,h.
    p = sp.Matrix(sp.symbols('p:3'))
    selected = ((1,0,0),(2,0,0),(0,1,1),(0,2,2),(2,1,1),(1,2,2),(0,1,2),(1,0,2))
    rows = []
    for qid,i,j in selected:
        q = basis[qid]
        v = -pair(p,B,p)*q + pair(q,B,p)*p
        w = -pair(p,B,p)*q + pair(p,B,q)*p
        h = 4*p.dot(p)*q - 4*p.dot(q)*p
        rows.append([sp.Poly(c,*p).coeff_monomial(p[i]*p[j]) for c in v.col_join(w).col_join(h)])
    K = sp.Matrix(rows)
    minors = [(-1)**i*K[:,[j for j in range(9) if j != i]].det(method='domain-ge') for i in range(9)]
    # The first six columns scale with B and the last three are constant.
    assert sp.degree(sp.gcd_list(minors),t) == 0
    assert any(sp.degree(v,t) == (5 if i<6 else 6) for i,v in enumerate(minors))
    v,w = sp.Matrix(minors[:3]),sp.Matrix(minors[3:6])
    L = sp.Matrix([[identity[i,j],(B[i,j]+B[j,i])/2,D[i,j]] for i,j in indices])
    linear_minors = [L[list(a),:].det(method='domain-ge') for a in combinations(range(6),3)]
    assert sp.degree(sp.gcd_list(linear_minors),t) == 0 and max(sp.degree(q,t) for q in linear_minors) == 3
    obstruction = (v*w.T+w*v.T)/2
    matrix = L.row_join(sp.Matrix([obstruction[i,j] for i,j in indices]))
    obstruction_minors = [matrix[list(a),:].det(method='domain-ge') for a in combinations(range(6),4)]
    divisor = sp.Poly(sp.gcd_list(obstruction_minors),t)
    assert divisor.degree() == 6 and divisor.gcd(divisor.diff()).degree() == 0
    assert max(sp.degree(q,t) for q in obstruction_minors) == 13
    skew = (B-B.T)/2
    axial = sp.Matrix([skew[1,2],skew[2,0],skew[0,1]])
    symmetric = (B+B.T)/2
    crossing = sp.Matrix.hstack(axial,symmetric*axial,D*axial).det(method='domain-ge')
    assert sp.Poly(crossing,t).monic() == divisor.monic()
    print('hyperplane chart: no divisorial linear rank drop; squarefree residual sextic on a test line')


def degree():
    section_expected = (553920,24624,132624,24624,24624)
    for u,w in (([1,32],[2,4,8,16]),([-17,19],[1,5,12,21]),([2,43],[-11,3,9,17])):
        top, section = resolved_integrals(u,w)
        assert sum(top) == 56928 and section == section_expected
    ordered_K, diagonal, dependence, E1, E2 = section_expected
    branch = diagonal - E1 + E2
    crossings = (dependence-2*E1-E2)//2
    type_ii_K = (ordered_K-branch)//2

    # General H-section has degrees h=6752 and t=2784; t denotes the support-hyperplane class.
    segre_E = [1,14,92]; chern_F = [1,-8,30]
    support_degree = sum(2**(6-j)*chern_F[j]*segre_E[2-j] for j in range(3))
    assert support_degree == 2784 and 6*6752-4*support_degree == crossings == 29376
    ribbon_K = 2*(7*6752+2*support_degree)-4*support_degree
    type_i_K = 5*400+18*20-3*(100+100)
    curve_K = type_i_K+type_ii_K+ribbon_K+4*crossings
    assert (type_i_K,type_ii_K,ribbon_K,curve_K) == (1760,264648,94528,478440)
    base_degree = 400+28464+2*6752
    g20 = 2**20 - 19*base_degree + curve_K
    dense = 1006207+17*g20; block = 1006208+16*g20
    assert (g20,dense,block) == (722024,13280615,12558592)
    print(f'ordered canonical degree={ordered_K}, branch points={branch}, hyperplane crossings={crossings}')
    print(f'base curve: degree {base_degree}, dualizing degree {curve_K}, arithmetic genus {1+curve_K//2}')
    print(f'g20={g20}, dense RCCD={dense}, block RCCD={block}')
    return g20


if __name__ == '__main__':
    evaluate_charts()
    hyperplane_pencil()
    degree()
