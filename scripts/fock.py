"""Exact singlet coordinates from canonical anticommutation and real ERI symmetry."""
from itertools import combinations_with_replacement as cwr, product
from collections import Counter
import random
import sympy as S


def ladder(det, modes):
    sign = 1
    for orbital, create in modes:
        bit = 1 << orbital
        if bool(det & bit) == create:
            return None, 0
        if (det & (bit-1)).bit_count() % 2:
            sign = -sign
        det ^= bit
    return det, sign


def excitation(state, i, a):
    out = Counter()
    for det, coef in state.items():
        for spin in range(2):
            target, sign = ladder(det, [(2*i+spin, False),(2*a+spin, True)])
            if sign:
                out[target] += sign*coef
    return {k:v for k,v in out.items() if v}


def column_matrix(states, dets):
    return S.Matrix([[state.get(d,0) for state in states] for d in dets])


class ExcitationModel:
    def __init__(self, m):
        self.m = m
        self.q = q = m-2
        self.singles = list(product(range(2), range(2,m)))
        self.doubles = list(reversed(list(cwr(range(2*q), 2))))
        # Reverse lex order of exponent tuples is lex order of the sorted words.
        def state(word):
            out = {15:1}
            for p in word:
                out = excitation(out, *self.singles[p])
            return out
        self.state = state
        quartic_words = []
        for w in cwr(range(2*q),4):
            if all(not (w[a]%q <= w[b]%q <= w[c]%q) for a,b,c in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]):
                quartic_words.append(w)
        self.quads = list(reversed(quartic_words))
        self.words = [()] + self.doubles + self.quads
        self.states = [state(w) for w in self.words]
        self.dets = sorted(set().union(*self.states))
        self.basis = column_matrix(self.states,self.dets)
        self.gram = self.basis.T*self.basis
        D = len(self.doubles)
        self.dual = self.gram.inv()*self.basis.T
        pairs = list(cwr(range(D),2))
        prodstates = [state(self.doubles[i]+self.doubles[j]) for i,j in pairs]
        product_matrix = column_matrix(prodstates,self.dets)
        coords = self.dual[D+1:,:]*product_matrix
        assert self.basis[:,D+1:]*coords == product_matrix
        self.forms = [S.zeros(D) for _ in self.quads]
        for k,form in enumerate(self.forms):
            for a,(i,j) in enumerate(pairs):
                form[i,j] = form[j,i] = coords[k,a]/2

    def physical(self,seed=43, *, lowering=None):
        m = self.m
        rng = random.Random(seed)
        pair = lambda a,b: tuple(sorted((a,b)))
        pairs = list(cwr(range(m),2))
        h = {p:rng.randint(-11,11) for p in pairs}
        eri = {p:rng.randint(-11,11) for p in cwr(pairs,2)}
        if lowering is not None:
            for (i, j), amplitude in zip(self.doubles, lowering, strict=True):
                eri[pair(self.singles[i], self.singles[j])] = (2 if i == j else 1)*amplitude
        modes = []
        for p,q in product(range(m),repeat=2):
            for spin in range(2):
                modes.append((2*h[pair(p,q)],[(2*q+spin,False),(2*p+spin,True)]))
            for r,s in product(range(m),repeat=2):
                v = eri[pair(pair(p,q),pair(r,s))]
                for a,b in product(range(2),repeat=2):
                    modes.append((v,[(2*q+a,False),(2*s+b,False),(2*r+b,True),(2*p+a,True)]))
        # H is assembled in an orthonormal determinant basis, then transformed.
        row={d:i for i,d in enumerate(self.dets)}
        H=S.zeros(len(row))
        for j,d in enumerate(self.dets):
            for coeff,ops in modes:
                target,sign=ladder(d,ops)
                if target in row:
                    H[row[target],j]+=coeff*sign
        assert H == H.T
        projected = self.dual*H*self.basis/2
        upper = 1+len(self.doubles)
        assert projected[0,upper:] == S.zeros(1,len(self.quads))
        assert self.gram*projected == projected.T*self.gram
        if lowering is not None:
            assert projected[1:upper,0] == S.Matrix(lowering)
        return projected[:upper,:]


def as_rows(mat):
    for row in mat.tolist():
        print(' '.join(str(v) for v in row))

if __name__=='__main__':
    import sys
    model=ExcitationModel(int(sys.argv[1]))
    if sys.argv[2]=='physical':
        as_rows(model.physical())
    elif sys.argv[2]=='gram':
        as_rows(model.gram)
    elif sys.argv[2]=='forms':
        for mat in model.forms:
            as_rows(mat)
