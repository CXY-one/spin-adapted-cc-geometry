import Mathlib

namespace SpinAdaptedCC
open Polynomial

/-- Cofactor kernel vector of the energy pencil, over the energy polynomial ring. -/
theorem energyCofactor {n : ℕ} (A : Matrix (Fin n) (Fin n) (Polynomial ℚ))
    (b : Matrix (Fin n) (Fin 1) (Polynomial ℚ)) :
    A * (A.adjugate * b) = A.det • b := by
  rw [← Matrix.mul_assoc, Matrix.mul_adjugate, Matrix.smul_mul, Matrix.one_mul]

/-- The coefficient responsible for the drop when the reference-to-quadruple row vanishes.
The polynomial arguments here are the cofactor entries of degrees at most ten.
We state this by building them from finite coefficient arrays. -/
noncomputable def lowPoly (a : Fin 11 → ℚ) : Polynomial ℚ :=
  ∑ i, monomial i.val (a i)

theorem lowDegree (a : Fin 11 → ℚ) : (lowPoly a).natDegree ≤ 10 := by
  unfold lowPoly
  apply Polynomial.natDegree_sum_le_of_forall_le
  intro i _
  exact (Polynomial.natDegree_monomial_le (a i)).trans (by omega)

theorem degreeTwentyOneCoeff (a d : Fin 11 → ℚ) (x y : Fin 11 → ℚ) :
    ((lowPoly a)*(X^11+lowPoly d) - lowPoly x*lowPoly y).coeff 21 = a 10 := by
  have hz (b c : Fin 11 → ℚ) : (lowPoly b * lowPoly c).coeff 21 = 0 := by
    apply coeff_eq_zero_of_natDegree_lt
    exact lt_of_le_of_lt (natDegree_mul_le.trans (Nat.add_le_add (lowDegree b) (lowDegree c))) (by decide)
  rw [mul_add, coeff_sub, coeff_add, hz, hz, add_zero, sub_zero]
  rw [show 21 = 10+11 by decide, coeff_mul_X_pow]
  classical
  unfold lowPoly
  rw [finset_sum_coeff, Finset.sum_eq_single (10 : Fin 11)]
  · change ((monomial 10) (a 10)).coeff 10 = a 10
    simp [coeff_monomial]
  · intro i _ hi
    have h : (i:ℕ) ≠ 10 := fun e => hi (Fin.ext e)
    simp [coeff_monomial,h,Ne.symm h]
  · simp

end SpinAdaptedCC
