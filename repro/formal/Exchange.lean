import Std

/-! Arithmetic certificates for the single-risk exchange and the next attainable
order statistic of the risk-set ratios. All variables are rational.
Products and sums over finite sets are supplied by the mathematical argument. -/
namespace RiskExchange

/-- Compare ratios after adding t or s to a common set with product P and sum G.
Both denominators have been cleared. -/
theorem compareId (P G s t : Rat) :
    ((P-1)*t*t+t)*(1+G*s*(s-1)) - ((P-1)*s*s+s)*(1+G*t*(t-1)) =
      (t-s)*(1+(P-1)*(s+t)-P*G*s*t) := by
  grind

/-- The difference factor at s=3,t=u with common set T plus 2,
multiplied by (u+1)^2 and expanded. -/
theorem baseTwo (n u : Rat) :
    (u+1)*(u+1)+(2*n-(u+1))*(u+1)*(u+3)-3*u*(n*(u+1)+2*n-2*(u+1))
      = -(u-2)*(2*(u+1)*(u+1)+(u+3)*(n-u-1)) := by
  grind

/-- The difference factor at s=2,t=u+1 with common set T plus 3,
multiplied by 2(u+1) and expanded. -/
theorem baseThree (n u : Rat) :
    2*(u+1)+(3*n-2*(u+1))*(u+3)-(n*(u+1)+6*n-6*(u+1))
      = 2*(u+1)*(n-u+1) := by
  grind

/-- Moving from two low risks to any larger number increases the comparison
denominator per low risk. Cross-multiplied difference, before testing its sign. -/
theorem edgeTwo (n a k : Rat) :
    2*(k+1)*((n-1)*k+a-1) - 3*k*(2*(n-1)+a-1)
      = (k-2)*(2*(n-1)*k-(a-1)) := by
  grind

/-- The increment of G when the selected risk u+1 moves down by one,
after clearing (u-1)u(u+1). -/
theorem energyGap (u : Rat) : (u+1) - (u-1) = 2 := by
  grind

/-- If risk 2 is already present, adding any new risk increases the ratio.
This is the cross-product difference times y(y-1). -/
theorem addRisk (P G y : Rat) (hp : 0 < P) (hg : 1 ≤ 2*G) (hy : 2 ≤ y) :
    1 ≤ G*P*y - (P-1) := by
  have h := Rat.mul_nonneg (show 0 ≤ G by grind) (show 0 ≤ y-2 by grind)
  have h' := Rat.mul_nonneg (show 0 ≤ P by grind) (show 0 ≤ G*y-1 by grind)
  grind

end RiskExchange
