import Mathlib
import Cofactor
import SpinRanks
import Excitation
import SixOrbital

namespace SpinAdaptedCC

def doubleDimension (m : ℚ) := (m-2)*(2*m-3)
def quadrupleDimension (m : ℚ) := (m-1)*(m-2)^2*(m-3)/12
def pureIndexDimension (m : ℚ) := (m-1)*(m-2)/2
def boundaryGap (m : ℚ) := pureIndexDimension m + quadrupleDimension m - 1 - doubleDimension m

theorem boundaryGap_positive (m : ℚ) (hm : 7 ≤ m) : 0 < boundaryGap m := by
  have eq : 12*boundaryGap m = (m-7)^4+20*(m-7)^3+131*(m-7)^2+304*(m-7)+108 := by
    unfold boundaryGap pureIndexDimension quadrupleDimension doubleDimension
    ring
  have h : 0 ≤ m-7 := by linarith
  have pos : 0 < (m-7)^4+20*(m-7)^3+131*(m-7)^2+304*(m-7)+108 := by positivity
  linarith

theorem chooseTwoCast (n : ℕ) : ((n.choose 2 : ℕ) : ℚ) = (n:ℚ) * (n-1) / 2 := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rw [Nat.choose_succ_succ n 1, Nat.cast_add, Nat.choose_one_right, ih]
    push_cast
    ring

theorem chooseThreeCast (n : ℕ) : ((n.choose 3 : ℕ) : ℚ) = (n:ℚ)*(n-1)*(n-2)/6 := by
  induction n with
  | zero => norm_num
  | succ n ih =>
    rw [Nat.choose_succ_succ n 2, Nat.cast_add, chooseTwoCast, ih]
    push_cast
    ring

theorem boundaryNarayana (n : ℕ) (hn : 6 ≤ n) :
    ((n.choose 2 : ℕ):ℚ) + ((n.choose 3 : ℕ):ℚ) * ((n.choose 2 : ℕ):ℚ) / n - 1 >
      doubleDimension ((n:ℚ)+1) := by
  have h : (6:ℚ) ≤ n := by exact_mod_cast hn
  have hpos : (n:ℚ) ≠ 0 := by linarith
  have hg := boundaryGap_positive ((n:ℚ)+1) (by linarith)
  unfold boundaryGap pureIndexDimension quadrupleDimension at hg
  rw [chooseTwoCast, chooseThreeCast]
  have heq : (n:ℚ)*(n-1)*(n-2)/6*((n:ℚ)*(n-1)/2)/n =
      ((n:ℚ)+1-1)*(n+1-2)^2*(n+1-3)/12 := by field_simp; ring
  rw [heq]
  linarith

theorem excessFive : (22:ℤ)*2^6-6*2^6-(6*8-(6*4-2))=998 := by decide

end SpinAdaptedCC
