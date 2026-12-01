"""Conic at infinite energy, checked in virtual determinant coordinates."""
from fock import *
from itertools import combinations


def veronese(M):
    # Two up and two down spin orbitals, written first all up then all down.
    pairs=list(combinations(range(2,5),2)); V=S.zeros(len(M.dets),6)
    for col,(i,j) in enumerate(cwr(range(3),2)):
        for a,b in set([(i,j),(j,i)]):
            seq=[2*k for k in pairs[a]]+[2*k+1 for k in pairs[b]]
            d=sum(1<<v for v in seq); inv=sum(x>y for x,y in combinations(seq,2))
            V[M.dets.index(d),col]+=(-1)**inv
    Z=M.dual[22:,:]*V
    assert M.basis[:,22:]*Z==V and Z.det()!=0
    return Z


def geometry(m=5):
    M=ExcitationModel(m); H=M.physical(); B=H[:,22:]; A=H[:,:22]; C=B[1:,:]; ell=A[0,1:]; z=S.Matrix(S.symbols('z:6')); t=C*z
    F=(ell*t)[0]*z-S.Matrix([(t.T*f*t)[0] for f in M.forms]); dt=A[1:,1:]*t
    F1=(A[0,:]*A*B*z)[0]*z-2*S.Matrix([(t.T*f*dt)[0] for f in M.forms]); jac=F.jacobian(z).row_join(F1)
    w=S.symbols('w:3'); Z=veronese(M); v=Z*S.Matrix([a*b for a,b in cwr(w,2)]); L=(ell*C*v)[0].expand(); sub=dict(zip(z,v)); assert all(S.expand(f.subs(sub)-L*b/2)==0 for f,b in zip(F,v)); print('conic',L)
    return M,A,B,Z,jac,z




def clean_certificate():
    import numpy as np
    from flint import nmod_mat,nmod_poly
    M,A,B,Z,_,_=geometry(); p=101
    def mod(mat):
        return np.array([int(S.Mod(v.p*pow(int(v.q),-1,p),p)) for v in mat],dtype=np.int64).reshape(mat.shape)
    a,b,v=map(mod,(A,B,Z)); c=b[1:,:]; ell=a[0,1:]; forms=[mod(f) for f in M.forms]; L=ell@c@v%p
    def ver(w): return np.array([x*y%p for x,y in cwr(w,2)])
    def quad(w): return int(L@ver(w)%p)
    o=next(np.array([i,j,1]) for i,j in product(range(p),repeat=2) if quad([i,j,1])==0)
    # Lines through o have directions (s,t,0). Other intersection point.
    def point(s,t):
        d=np.array([s,t,0]); return (quad(d)*o-(quad(o+d)-quad(d))*d)%p
    def jac(w):
        z=v@ver(w)%p; t=c@z%p; dt=a[1:,1:]@t%p
        J=(np.eye(6,dtype=np.int64)*int(ell@t)+np.outer(z,ell@c)-2*np.array([t@f@c for f in forms]))%p
        extra=(int(a[0,:]@a@b@z)*z-2*np.array([t@f@dt for f in forms]))%p
        return np.column_stack((J,extra))
    def det(mat):return int(nmod_mat(mat.tolist(),p).det())
    def rank(mat):return nmod_mat(mat.tolist(),p).rank()
    def interpolate(values):
        # Newton forward interpolation at 0,...,24.
        f=nmod_poly([],p); term=nmod_poly([1],p)
        for k in range(len(values)):
            f+=term*int(values[0]); values=np.diff(values)%p
            term*=nmod_poly([-k,1],p)*pow(k+1,-1,p)
        return f
    assert len({tuple(int(k) for k in point(i,1)) for i in range(25)})==25
    # 5-column minors use at most four linear-in-z columns plus one quadratic,
    # hence binary degree <=24 on the rational normal quartic.
    mats=[jac(point(i,1)) for i in range(25)]; g=nmod_poly([],p)
    for ri in combinations(range(6),5):
        for ci in combinations(range(7),5):
            h=interpolate([det(J[np.ix_(ri,ci)]) for J in mats]);g=g.gcd(h)
            if g.degree()==0: break
        if g.degree()==0:break
    assert g.degree()==0 and rank(jac(point(1,0)))==5
    ll=list(map(int,L)); a0,b0,c0,d0,e0,f0=ll
    assert det(np.array([[2*a0,b0,c0],[b0,2*d0,e0],[c0,e0,2*f0]])%p)!=0
    # PBH controllability criterion via the span of A^j B.
    assert rank(np.column_stack((b,a@b)))==12
    blocks=[b];
    while rank(np.column_stack(blocks))<22:
        blocks.append(a@blocks[-1]%p)
        assert len(blocks)<=22
    print('mod',p,'base conic smooth; all 5-minors gcd=1, infinity rank 5; pencil controllable')

if __name__=='__main__':
    clean_certificate()
