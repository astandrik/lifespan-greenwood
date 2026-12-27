import OrderKernels
import BlockSlide
import Exchange

/-! Independent signatures for the finite rational steps in the paper. -/

open OrderKernels

example (ts : List Term) (r q : Rat) (ht : Aligned ts)
    (h : ∀ u ∈ ts, u.r ≤ r ∧ u.q ≤ q) :
    0 ≤ paired ts + (r*q)*mass ts - r*score ts - q*rate ts :=
  tailGap ts r q ht h

example (ts : List Term) (h : Aligned ts) :
    rate ts * score ts ≤ paired ts * mass ts :=
  chebyshev ts h

example (N a k : Rat) (h : a ≤ N) (h' : 2 ≤ a) (hk : 1 ≤ k) :
    2*k*(N+a-2) ≤ (k+1)*((N-1)*k+a-1) :=
  edge N a k h h' hk

example (l : List (Rat × Rat)) (s U : Rat) (hs : 0 ≤ s) (ok : PathOK s U l) :
    discrepancy l ≤ excess l + 2*U*s :=
  prefixGap l s U hs ok

example (l : List (Rat × Rat)) (U : Rat) (h : PathOK 0 U l) :
    discrepancy l ≤ excess l :=
  packing l U h

example (x y t k : Rat) :
    let u := t*x + (1-t)*y
    t*k*x*x*(1+k*y)*(1+k*u) + (1-t)*k*y*y*(1+k*x)*(1+k*u)
        - k*u*u*(1+k*x)*(1+k*y) =
      k*t*(1-t)*(x-y)*(x-y) :=
  BlockSlide.gapId x y t k

example (r t ax ay dx dy du : Rat) (p : 0 < r) (q : 0 < t) (u : t < 1)
    (hx : r*dx ≤ ax) (hy : r*dy ≤ ay) (g : du < t*dx+(1-t)*dy) :
    r*du < t*ax+(1-t)*ay :=
  BlockSlide.slide r t ax ay dx dy du p q u hx hy g

example (n a k : Rat) :
    (n*k+(a-1-k))*(k+1) + n*(n-a)*k =
      (a-1-k)*(k+1) + n*k*(n-a+k+1) :=
  BlockSlide.blocks n a k

example (u v a b x y : Rat) (h : a*v ≤ b*u) (z : y ≤ x) :
    (u+v)*(a*x+b*y) ≤ (a+b)*(u*x+v*y) :=
  BlockSlide.merge u v a b x y h z

example (g q z u t : Rat) (ht : 0 ≤ (t*q-u)*(u-z)) (hg : 0 ≤ g) :
    2*t*g*q*(z-u) ≤ g*(z*z-u*u) :=
  BlockSlide.supportId g q z u t ht hg

example (P G s t : Rat) :
    ((P-1)*t*t+t)*(1+G*s*(s-1)) - ((P-1)*s*s+s)*(1+G*t*(t-1)) =
      (t-s)*(1+(P-1)*(s+t)-P*G*s*t) :=
  RiskExchange.compareId P G s t

example (n u : Rat) :
    (u+1)*(u+1)+(2*n-(u+1))*(u+1)*(u+3)-3*u*(n*(u+1)+2*n-2*(u+1))
    = -(u-2)*(2*(u+1)*(u+1)+(u+3)*(n-u-1)) :=
  RiskExchange.baseTwo n u

example (n u : Rat) :
    2*(u+1)+(3*n-2*(u+1))*(u+3)-(n*(u+1)+6*n-6*(u+1))
    = 2*(u+1)*(n-u+1) :=
  RiskExchange.baseThree n u

example (n a k : Rat) :
    2*(k+1)*((n-1)*k+a-1)-3*k*(2*(n-1)+a-1)
    = (k-2)*(2*(n-1)*k-(a-1)) :=
  RiskExchange.edgeTwo n a k

example (u : Rat) : (u+1)-(u-1)=2 :=
  RiskExchange.energyGap u

example (P G y : Rat) (hp : 0 < P) (hg : 1 ≤ 2*G) (hy : 2 ≤ y) :
    1 ≤ G*P*y-(P-1) :=
  RiskExchange.addRisk P G y hp hg hy

#print axioms RiskExchange.compareId
#print axioms RiskExchange.baseTwo
#print axioms RiskExchange.baseThree
#print axioms RiskExchange.edgeTwo
#print axioms RiskExchange.energyGap
#print axioms RiskExchange.addRisk
#print axioms OrderKernels.tailGap
#print axioms OrderKernels.chebyshev
#print axioms OrderKernels.edge
#print axioms OrderKernels.prefixGap
#print axioms OrderKernels.packing
#print axioms BlockSlide.gapId
#print axioms BlockSlide.slide
#print axioms BlockSlide.blocks
#print axioms BlockSlide.merge
#print axioms BlockSlide.supportId
