import Std

/-! Finite rational algebra used for the count factor and the packed-vector certificate. -/

namespace OrderKernels

/-- A weight, a local effective sample size, and a product of two tail areas. -/
structure Term where
  w : Rat
  r : Rat
  q : Rat

/-- Nonnegative weights with two coordinates in common descending order. -/
def Aligned : List Term → Prop
  | [] => True
  | t :: ts => 0 ≤ t.w ∧ (∀ u ∈ ts, u.r ≤ t.r ∧ u.q ≤ t.q) ∧ Aligned ts

/-- Weighted sum on a finite list. -/
def total (f : Term → Rat) : List Term → Rat
  | [] => 0
  | t :: ts => t.w * f t + total f ts

def mass := total (fun _ ↦ 1)
def rate := total (fun t ↦ t.r)
def score := total (fun t ↦ t.q)
def paired := total (fun t ↦ t.r*t.q)

/-- The contribution from pairing an extra term with an entire ordered tail. -/
theorem tailGap (l : List Term) (r q : Rat) (hl : Aligned l)
    (h : ∀ t ∈ l, t.r ≤ r ∧ t.q ≤ q) :
    0 ≤ paired l + (r*q)*mass l - r*score l - q*rate l := by
  induction l with
  | nil =>
    simp only [paired, mass, rate, score, total]
    grind
  | cons t l ih =>
    obtain ⟨hw, _, ha⟩ := hl
    have h1 := ih ha (fun u hu ↦ h u (List.mem_cons_of_mem _ hu))
    obtain ⟨hr, hq⟩ := h t (by simp)
    have h2 := Rat.mul_nonneg hw (Rat.mul_nonneg (show 0 ≤ r-t.r by grind)
      (show 0 ≤ q-t.q by grind))
    simp only [paired, mass, rate, score, total] at h1 ⊢
    grind

/-- Weighted Chebyshev inequality, in the form used for Greenwood terms. -/
theorem chebyshev (l : List Term) (hl : Aligned l) :
    rate l * score l ≤ paired l * mass l := by
  induction l with
  | nil =>
    simp only [paired, mass, rate, score, total]
    grind
  | cons t l ih =>
    obtain ⟨hw, ho, ha⟩ := hl
    have h1 := ih ha
    have h2 := Rat.mul_nonneg hw (tailGap l t.r t.q ha ho)
    simp only [paired, mass, rate, score, total] at h1 h2 ⊢
    grind

/-- The denominator deciding which two edge blocks minimize the count ratio. -/
theorem edge (n a k : Rat) (hn : a ≤ n) (ha : 2 ≤ a) (hk : 1 ≤ k) :
    2*k*(n+a-2) ≤ (k+1)*((n-1)*k+a-1) := by
  have h1 := Rat.mul_nonneg (show 0 ≤ n-1 by grind) (show 0 ≤ k-1 by grind)
  have h2 := Rat.mul_nonneg (show 0 ≤ k-1 by grind) (show 0 ≤ (n-1)*k-(a-1) by grind)
  grind

/-- A valid majorization path. The left member is the more dispersed one.
The initial prefix advantage is s. The next right coordinate is at most U. -/
def PathOK : Rat → Rat → List (Rat × Rat) → Prop
  | s, _, [] => s = 0
  | s, U, (x,y) :: l => y ≤ U ∧ 0 ≤ s+x-y ∧ PathOK (s+x-y) y l

def excess : List (Rat × Rat) → Rat
  | [] => 0
  | (x,y) :: l => x*x - y*y + excess l

def discrepancy : List (Rat × Rat) → Rat
  | [] => 0
  | (x,y) :: l => (x-y)*(x-y) + discrepancy l

/-- A summation by parts with prefix slack gives a quadratic remainder. -/
theorem prefixGap (l : List (Rat × Rat)) (s U : Rat) (hs : 0 ≤ s) (ok : PathOK s U l) :
    discrepancy l ≤ excess l + 2*U*s := by
  induction l generalizing s U with
  | nil =>
    have : s = 0 := ok
    simp only [this, discrepancy, excess]
    grind
  | cons t l ih =>
    rcases t with ⟨x,y⟩
    obtain ⟨hy, hn, hh⟩ := ok
    have h1 := ih (s+x-y) y hn hh
    have h2 := Rat.mul_nonneg (show 0 ≤ U-y by grind) hs
    simp only [excess, discrepancy]
    grind

/-- The packed vector bounds the sum of squares with an explicit equality test. -/
theorem packing (l : List (Rat × Rat)) (U : Rat) (ok : PathOK 0 U l) :
    discrepancy l ≤ excess l := by
  have h := prefixGap l 0 U (by decide) ok
  grind

end OrderKernels
