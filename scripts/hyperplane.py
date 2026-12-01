from fock import *

def hyperplane_point():
    M=ExcitationModel(5); target=ExcitationModel(6); rng=random.Random(2026)
    x=S.Matrix([0 if a>=3 else rng.randrange(-4,5) for a,b in M.doubles]); ci=[i for i,(a,b) in enumerate(M.doubles) if a>=3]
    jac=S.Matrix.vstack(*[(2*f*x).T for f in M.forms]); rhs=S.Matrix([-(x.T*f*x)[0] for f in M.forms]);x[ci[0]:ci[-1]+1,0]=jac[:,ci].inv()*rhs
    xx=S.zeros(36,1)
    for i,w in enumerate(M.doubles):xx[target.doubles.index(tuple(4*(j//3)+j%3 for j in w))]=x[i]
    assert all((xx.T*f*xx)[0]==0 for f in target.forms)
    J=S.Matrix.vstack(*[(2*f*xx).T for f in target.forms]);print('hyperplane point in six orbitals, Jacobian rank',J.rank());return J
if __name__=='__main__':hyperplane_point()
