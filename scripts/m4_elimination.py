"""Exact cofactor eliminant in energy for the three m=4 families."""
from fock import ExcitationModel
import random
import sympy as S


def report():
    model = ExcitationModel(4)
    form, = model.forms
    G = model.gram
    rng = random.Random(43)
    M = S.Matrix(12,12,lambda i,j:rng.randrange(-12,13))
    dense = (G.inv()*(M+M.T))[:11,:]
    zero = dense.copy()
    zero[0,11]=0
    E=S.Symbol('E')
    for family,H in [('dense',dense),('block',zero),('physical',model.physical())]:
        A,b=H[:,:11],H[:,11]
        d=S.Poly(A.charpoly(E).as_expr(),E)
        # (EI-A)adj(EI-A)b = det(EI-A)b using Cayley-Hamilton.
        v=b
        coeff=[v]
        for a in d.all_coeffs()[1:-1]:
            v=A*v+a*b
            coeff.append(v)
        assert A*v + d.TC()*b == S.zeros(11,1)
        def pol(i):
            return S.Poly.from_list([v[i] for v in coeff],E,domain=S.QQ)
        u=pol(0)
        x=[pol(i) for i in range(1,11)]
        F=u*d-sum((form[i,j]*x[i]*x[j] for i in range(10) for j in range(10) if form[i,j]),S.Poly(0,E))
        assert F.degree()==(21 if family=='dense' else 20)
        assert F.gcd(F.diff()).degree()==F.gcd(u).degree()==F.gcd(d).degree()==0
        assert d.gcd(u).degree()==0
        print(family, 'degree',F.degree(), 'all simple, affine, full-rank pencil')

if __name__=='__main__':
    report()
