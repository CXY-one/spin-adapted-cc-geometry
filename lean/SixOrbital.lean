import Mathlib

namespace SpinAdaptedCC

/-- The ordered mixed amplitudes on a virtual two-plane, in determinant coordinates. -/
theorem mixedPlaneDet {K : Type*} [Field K] [CharZero K] (w a b c d : K)
    (hw : w^2 = -3) :
    a*d - ((b+c+w*(b-c))/2) * ((b+c-w*(b-c))/2) =
      a*d - b^2 + b*c - c^2 := by
  linear_combination ((b-c)^2/4) * hw

variable {K : Type*} [CommRing K]

def witt (p q : Fin 4 → K) : K :=
  p 0*q 1 + p 1*q 0 + p 2*q 2

def exceptionalMixed (a b c d h : K) (p q : Fin 4 → K) : K :=
  p 0*(a*q 0 + b*q 1 + c*q 2 + q 3) + p 1*(4*d*q 0 + 4*h*q 2) +
  p 2*(-8*h*q 1 + 4*d*q 2)

def exceptionalLast (a b c d h : K) (p q : Fin 4 → K) : K :=
  p 0*(2*d*a*q 0 + d*b*q 1 + (d*c+h*a)*q 2 + d*q 3) +
  p 1*(d*b*q 0 + 16*h^2*q 1 + h*(b-8*d)*q 2) +
  p 2*((d*c+h*a)*q 0 + h*(b-8*d)*q 1 + (4*d^2+2*h*c)*q 2 + h*q 3) +
  p 3*(d*q 0 + h*q 2)

/-- Every sectional equation vanishes on the five-parameter rank-three normal form. -/
theorem exceptionalSection (a b c d h : K) (p q : Fin 4 → K) :
    2 * (witt p p * exceptionalLast a b c d h q q +
      witt q q * exceptionalLast a b c d h p p -
      2 * witt p q * exceptionalLast a b c d h p q) =
    exceptionalMixed a b c d h p p * exceptionalMixed a b c d h q q -
      exceptionalMixed a b c d h p q * exceptionalMixed a b c d h q p := by
  unfold witt exceptionalMixed exceptionalLast
  ring

/-- The sectional adjunction and graph-count arithmetic, after inserting the geometric inputs. -/
theorem sixDegreeArithmetic :
    let d : ℤ := 2*6752+400+28464
    let k : ℤ := 1760+(553920-24624)/2+94528+4*29376
    let b : ℤ := 2^20-19*d+k
    b = 722024 ∧ 1006207+17*b = 13280615 ∧ 1006208+16*b = 12558592 := by
  decide

/-- The obstruction in the coefficients of two monic cubics with zero quadratic terms. -/
theorem tripleSumObstruction (p q r s : K) :
    let a := p+r
    let b := q+s
    let c := p*r
    let d := p*s+q*r
    let e := q*s
    d^2-a*b*d+a^2*e+c*b^2-4*c*e = 0 := by
  dsimp
  ring

/-- A scalar three-by-three matrix that is a sum of two weighted squares has zero scalar. -/
theorem scalarOfTwoSquares {F : Type*} [Field F] (a b c : F) (u v : Fin 3 → F)
    (h : (fun i j => a*u i*u j + b*v i*v j : Matrix (Fin 3) (Fin 3) F) =
      Matrix.diagonal (fun _ => c)) : c = 0 := by
  have hz : Matrix.det (fun i j : Fin 3 => a*u i*u j + b*v i*v j) = 0 := by
    rw [Matrix.det_fin_three]
    ring
  rw [h, Matrix.det_diagonal, Fin.prod_univ_three] at hz
  simpa using hz

/-- Arithmetic of the four support cuts and the disjoint paired cut. -/
theorem physicalBoundaryArithmetic :
    (12558592 : ℤ) - (640+2*272+76+32) = 12557300 := by decide

end SpinAdaptedCC
