from fock import *
from conic import veronese
import subprocess,sys


def audit():
    M=ExcitationModel(5); D=21; F=M.forms
    # Check T^2/2 with an independent permanent quotient calculation.
    expected=[S.zeros(D) for _ in F]
    for line in subprocess.check_output([sys.executable,str(__import__('pathlib').Path(__file__).with_name('build_q_m5.py'))],text=True).splitlines():
        if line.startswith('Q,'):
            k,i,j,c=map(int,line.split(',')[1:]); expected[k][i,j]=expected[k][j,i]=S.Rational(c,2 if i==j else 4)
    assert expected==F
    # All independent double de-excitation bras, first evaluate on one fully paired virtual plane.
    v=S.eye(6)[:,0]; full=M.basis[:,22:]*v; G=M.gram[1:22,1:22]; columns=[]
    for g in M.doubles:
        overlaps=[]
        for h in M.doubles:
            state=M.state(g+h); overlaps.append(sum(state.get(d,0)*a for d,a in zip(M.dets,full)))
        columns.append(G.inv()*S.Matrix(overlaps))
    C=S.Matrix.hstack(*columns)
    for k,f in enumerate(F):assert C.T*f*C==v[k]*(G*C+C.T*G)/4
    print('Fock and permanent tables agree; polarized identity on all 21 lowering coefficients')
    M6=ExcitationModel(6); A=M6.physical(); B=A[:,37:];
    from flint import nmod_mat
    def rank101(T):
        return nmod_mat([[int(v.p)*pow(int(v.q),-1,101)%101 for v in row] for row in T.tolist()],101).rank()
    assert rank101(B)==20 and rank101(B.row_join(A[:,:37]*B))==37
    print('m6 pencil has full rank over the entire energy line')
    from hyperplane import hyperplane_point
    assert hyperplane_point().rank()==17

if __name__=='__main__':audit()
