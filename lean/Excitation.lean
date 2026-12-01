import Mathlib

namespace SpinAdaptedCC
open MvPolynomial
abbrev ExcPoly (q : ℕ) := MvPolynomial (Fin 2 × Fin q) ℚ

noncomputable def cubic {q : ℕ} (i j k : Fin 2) (a b c : Fin q) : ExcPoly q :=
  X (i,a)*X (j,b)*X (k,c) + X (i,a)*X (j,c)*X (k,b) +
  X (i,b)*X (j,a)*X (k,c) + X (i,b)*X (j,c)*X (k,a) +
  X (i,c)*X (j,a)*X (k,b) + X (i,c)*X (j,b)*X (k,a)

noncomputable def excitationIdeal (q : ℕ) : Ideal (ExcPoly q) := Ideal.span
  {p | ∃ i j k a b c, p = cubic i j k a b c}

abbrev ExcRing (q : ℕ) := ExcPoly q ⧸ excitationIdeal q
noncomputable def generator {q : ℕ} (i : Fin 2) (a : Fin q) : ExcRing q :=
  Ideal.Quotient.mk _ (X (i,a))

theorem pureTriple {q : ℕ} (i : Fin 2) (a b c : Fin q) :
    generator i a * generator i b * generator i c = 0 := by
  let M : ExcPoly q := X (i,a)*X (i,b)*X (i,c)
  have h : cubic i i i a b c ∈ excitationIdeal q :=
    Ideal.subset_span ⟨i,i,i,a,b,c,rfl⟩
  have heq : M = C (1/6 : ℚ) * cubic i i i a b c := by
    unfold M cubic
    have hc : (6 : ExcPoly q) * C (1/6 : ℚ) = 1 := by
      have hh := congrArg (C : ℚ →+* ExcPoly q) (show (6:ℚ)*(1/6)=1 by norm_num)
      simpa only [map_mul, map_ofNat, map_one] using hh
    linear_combination -(X (i,a)*X (i,b)*X (i,c))*hc
  unfold generator
  rw [← map_mul, ← map_mul, Ideal.Quotient.eq_zero_iff_mem]
  change M ∈ _
  rw [heq]
  exact Ideal.mul_mem_left _ _ h

noncomputable def pureAmplitude {q : ℕ} (i : Fin 2) (t : Fin q × Fin q → ExcRing q) :=
  ∑ p, t p * (generator i p.1 * generator i p.2)

theorem pureSquare {q : ℕ} (i : Fin 2) (t : Fin q × Fin q → ExcRing q) :
    (pureAmplitude i t)^2 = 0 := by
  simp only [pureAmplitude, pow_two, Finset.sum_mul, Finset.mul_sum]
  apply Finset.sum_eq_zero
  intro p _
  apply Finset.sum_eq_zero
  intro s _
  linear_combination (t p * t s * generator i s.2) * pureTriple i p.1 p.2 s.1

end SpinAdaptedCC
