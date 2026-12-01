"""Fixed-point formula on successive Grassmannian determinantal blowups."""
from itertools import combinations, product
from fractions import Fraction
from math import prod


def charts(block, free, loss=0):
    """Yield (weight of fixed divisor, Euler tangent class) over one fixed plane."""
    r=len(block)
    if r<=1:
        yield loss, prod(free)*prod(v for row in block for v in row)
        return
    for i,j in product(range(r),repeat=2):
        e=block[i][j]
        new_free=[*free,e]
        new_free.extend(block[i][b]-e for b in range(r) if b!=j)
        new_free.extend(block[a][j]-e for a in range(r) if a!=i)
        new_block=[[block[a][b]-e for b in range(r) if b!=j] for a in range(r) if a!=i]
        yield from charts(new_block,new_free,loss+(r-1)*e)


def localization(k,m):
    w=[2**i for i in range(m)]; physical=Fraction(); dense=Fraction()
    for I in combinations(range(m),k):
        swaps=[i for i in I if i>=k]; missing=[b for b in range(k) if b not in I]
        tangent=[w[b]-w[i] for i in I for b in range(m) if b not in I]
        H=-sum(w[i] for i in I)
        block=[[w[b]-w[i] for i in swaps] for b in missing]
        free=[w[b]-w[i] for i in I for b in range(m) if b not in I and not(i in swaps and b in missing)]
        for loss,den in charts(block,free):
            L=H-loss
            physical+=Fraction(prod(t+L for t in tangent),den)
            dense+=Fraction(sum(L**(len(tangent)-i)*(2*H)**i for i in range(len(tangent)+1)),den)
    assert physical.denominator==dense.denominator==1
    return int(physical),int(dense)

if __name__=='__main__':
    for k,m in [(1,5),(2,4),(2,5),(2,6),(2,7),(3,6),(3,7)]: print(k,m,localization(k,m))
