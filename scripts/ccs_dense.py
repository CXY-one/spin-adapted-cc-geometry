"""Multidegrees of the graph of the big cell of Gr(2,m) in its Veronese square."""
from math import comb


def integral(n,h,j):
    # Coefficient of x^(n-1)y^(n-2) in (x-y)(x+y)^h s_j(S*+S*)
    if n<2 or j<0:return 0
    def C(a,b):return comb(a,b) if 0<=b<=a else 0
    return (-1)**j*sum((a+1)*(j-a+1)*(C(h,n-2-a)-C(h,n-1-a)) for a in range(j+1))

def multidegrees(m):
    d=2*(m-2); deg=integral(m,d,0)
    return [2**i*(deg-sum(comb(d-i,j)*integral(m-2,d-j,j-4) for j in range(4,d-i+1))) for i in range(d+1)]

if __name__=='__main__':
    for m in range(4,9):
        g=multidegrees(m);assert g[0]==1;print(m,g,sum(g))
