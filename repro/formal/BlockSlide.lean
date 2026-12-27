import Std

/-! Ordered risk blocks and linear-over-convex comparisons over rational scalars. -/
namespace BlockSlide

/-- Secant gap for the variable block of the Greenwood denominator, after
multiplication by the three positive denominators. -/
theorem gapId (x y t k : Rat) :
    let u := t*x + (1-t)*y
    t*k*x*x*(1+k*y)*(1+k*u) + (1-t)*k*y*y*(1+k*x)*(1+k*u)
        - k*u*u*(1+k*x)*(1+k*y) =
      k*t*(1-t)*(x-y)*(x-y) := by
  dsimp
  grind

/-- The numerator is affine and the strictly convex denominator has a
positive secant gap. A positive common lower certificate becomes strict. -/
theorem slide (r t ax ay dx dy du : Rat) (rpos : 0 < r) (h0 : 0 < t) (h1 : t < 1)
    (hx : r*dx ≤ ax) (hy : r*dy ≤ ay) (gap : du < t*dx+(1-t)*dy) :
    r*du < t*ax+(1-t)*ay := by
  have h2 := Rat.mul_nonneg (show 0 ≤ t by grind) (show 0 ≤ ax-r*dx by grind)
  have h3 := Rat.mul_nonneg (show 0 ≤ 1-t by grind) (show 0 ≤ ay-r*dy by grind)
  have h4 := Rat.mul_pos rpos (show 0 < t*dx+(1-t)*dy-du by grind)
  grind

/-- Equal weights on adjacent early and late blocks, expressed as a
cross-multiplied identity for the ratio in the manuscript. -/
theorem blocks (n a k : Rat) :
    (n*k+(a-1-k))*(k+1) + n*(n-a)*k =
      (a-1-k)*(k+1) + n*k*(n-a+k+1) := by
  grind

/-- Pooling increasing slopes over two blocks raises the objective
on decreasing block averages, after clearing the positive total weight. -/
theorem merge (u v a b x y : Rat) (h : a*v ≤ b*u) (z : y ≤ x) :
    (u+v)*(a*x+b*y) ≤ (a+b)*(u*x+v*y) := by
  have h1 := Rat.mul_nonneg (show 0 ≤ b*u-a*v by grind) (show 0 ≤ x-y by grind)
  grind

/-- Summing this local identity at a saturated or free coordinate gives
the support certificate when the two energies agree. -/
theorem supportId (g q z u t : Rat)
    (ht : 0 ≤ (t*q-u)*(u-z)) (hg : 0 ≤ g) :
    2*t*g*q*(z-u) ≤ g*(z*z-u*u) := by
  have hz : 0 ≤ (z-u)*(z-u) := by
    rcases (@Rat.le_total z u) with a | a
    · have h := Rat.mul_nonneg (show 0 ≤ u-z by grind) (show 0 ≤ u-z by grind)
      grind
    · exact Rat.mul_nonneg (by grind) (by grind)
  have h1 := Rat.mul_nonneg hg hz
  have h2 := Rat.mul_nonneg hg ht
  grind

end BlockSlide
