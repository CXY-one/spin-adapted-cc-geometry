from pathlib import Path
from fock import *


def emit():
    text='''import Mathlib.Data.Matrix.Rank

namespace SpinAdaptedCC
set_option maxHeartbeats 0
set_option maxRecDepth 200000
private def readRat {a b : Nat} (data : List (List ℚ)) : Matrix (Fin a) (Fin b) ℚ :=
  fun i j => (data[i.val]!).getD j.val 0
private theorem split_rank {m n r : Nat}
    (T : Matrix (Fin m) (Fin n) ℚ) (C : Matrix (Fin m) (Fin r) ℚ)
    (B : Matrix (Fin r) (Fin n) ℚ) (I : Matrix (Fin r) (Fin m) ℚ)
    (J : Matrix (Fin n) (Fin r) ℚ) (hT : T = C * B) (hC : I * C = 1)
    (hB : B * J = 1) : T.rank = r := by
  apply le_antisymm
  · rw [hT]
    exact (Matrix.rank_mul_le_left _ _).trans C.rank_le_width
  · have h : I * T * J = 1 := by rw [hT, ← Matrix.mul_assoc I, hC, Matrix.one_mul, hB]
    have lower := (Matrix.rank_mul_le_left (I * T) J).trans (Matrix.rank_mul_le_right I T)
    simpa [h] using lower
'''
    mats=ExcitationModel(5).forms; M4=ExcitationModel(4); M6=ExcitationModel(6)
    def diff(M):
        # Pure first-row amplitudes give an exact zero with a chosen Jacobian.
        x=S.Matrix([int(i==j and j<M.q) for i,j in M.doubles]);return S.Matrix.vstack(*[(2*f*x).T for f in M.forms])
    for n,M in [('four',M4.forms[0]),('orbit1',mats[0]),('orbit2',mats[0]+mats[2]),('orbit3',mats[0]+mats[2]+mats[5]),('jacFive',diff(ExcitationModel(5))),('jacSix',diff(M6))]:
        cols=list(M.rref()[1]);r=len(cols); C=M[:,cols]; rows=list(C.T.rref()[1]); I=C[rows,:].inv()*S.eye(M.rows)[rows,:]; B=I*M; J=S.eye(M.cols)[:,cols]; assert I*C==B*J==S.eye(r) and M==C*B
        for suffix,mat in [('',M),('C',C),('B',B),('I',I),('J',J)]:
            priv='private ' if suffix else '';text+=f'\n{priv}def {n}{suffix} : Matrix (Fin {mat.rows}) (Fin {mat.cols}) ℚ :=\n  readRat {mat.tolist()}\n'
        text+=f'\ntheorem {n}_rank : {n}.rank = {r} := by\n  apply split_rank {n} {n}C {n}B {n}I {n}J\n  all_goals ext i j; revert i j; decide +kernel\n';print(n,r)
    return text+'\nend SpinAdaptedCC\n'
if __name__=='__main__':
    import sys
    out=Path(__file__).resolve().parents[1]/'lean'/'SpinRanks.lean'; text=emit()
    if '--check' in sys.argv:assert out.read_text(encoding='utf8')==text
    else:out.write_text(text,encoding='utf8')
