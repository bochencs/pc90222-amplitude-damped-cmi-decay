import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Linarith

/- Algebraic certificates for PC-90222. Proofs work over any linear ordered field.
   A, B are interior parameters. E, F are the two-step boundary parameters.
   The time-dependent bounds are w and u. The decrement is stepSize. -/
namespace PC90222
set_option maxHeartbeats 12000000
set_option maxRecDepth 8000
set_option linter.unusedVariables false
set_option linter.unusedSimpArgs false
variable {K : Type} [Field K] [LinearOrder K] [IsStrictOrderedRing K]

def A (g : K) := 1 + g^2
def B (g : K) := (1 + g/3)^2 * (1 - g) * (1 - g/3)
def G (g : K) := 2*g - g^2
def E (g : K) := 1 + (G g)^2
def F (g : K) := (1 - G g) * (1 - G g/3)
def w (g x : K) := 1 + g + x
def u (g x : K) := 1 + 3*g/2 + x
def stepSize (g : K) := g^2 / 100
def both (a b e f : K) := (3*b*f + b*e + a*f)/5

theorem fullExpansion (a b e f : K) :
    (a+3*b)*(e+3*f) = a*e + 15*both a b e f := by unfold both; ring

theorem positiveWeights (a b e f : K) (hb : 0 ≤ b) (hf : 0 ≤ f)
    (ha : b ≤ a) (he : f ≤ e) :
    0 ≤ both a b e f ∧ both a b e f ≤ a*e := by
  have h1 := mul_le_mul ha he hf (hb.trans ha)
  have h2 := mul_le_mul_of_nonneg_right ha (hf.trans he)
  have h3 := mul_le_mul_of_nonneg_left he (hb.trans ha)
  have h4 := hb.trans ha
  have h5 := hf.trans he
  unfold both
  constructor
  · positivity
  · linarith

theorem readingOne (g : K) (hg : 0 < g) (hc : g ≤ 3/5) :
    1 + ((w g 0)^2 - 1)/15 ≤ 1 + 3*g/10 := by
  unfold w
  nlinarith [mul_le_mul_of_nonneg_left hc hg.le]

theorem readingTwo (g : K) (hg : 0 < g) (hc : g ≤ 3/5) :
    1 + ((w g 0)^2 - 1)/5 ≤ (1 + 3*g/10)^2 := by
  unfold w
  nlinarith [mul_le_mul_of_nonneg_left hc hg.le]

theorem strictGain (g : K) (hg : 0 < g) :
    1 + 3*g/10 < 1 + g/3 := by linarith

theorem interiorWeight (g x : K) (hg : 0 ≤ g) (hc : 0 ≤ 3/5 - g)
    (hx : 0 ≤ x) (ht : 0 ≤ 1 - x) :
    0 ≤ A g - B g := by
  calc
    A g - B g = g^1*(2/3 + 104/75*g^1 + 13/135*(3/5-g)*g^1 + 1/27*(3/5-g)*g^2) := by
      simp only [A, B, E, F, G, w, u, stepSize, both]
      ring
    _ ≥ 0 := by positivity

theorem endWeight (g x : K) (hg : 0 ≤ g) (hc : 0 ≤ 3/5 - g)
    (hx : 0 ≤ x) (ht : 0 ≤ 1 - x) :
    0 ≤ E g - F g := by
  calc
    E g - F g = g^1*(188/75 + 4/15*(3/5-g) + 8/3*(3/5-g)*g^1 + 2/3*g^3) := by
      simp only [A, B, E, F, G, w, u, stepSize, both]
      ring
    _ ≥ 0 := by positivity

theorem singleInterior (g x : K) (hg : 0 ≤ g) (hc : 0 ≤ 3/5 - g)
    (hx : 0 ≤ x) (ht : 0 ≤ 1 - x) :
    0 ≤ w g x - stepSize g - (A g + B g*((w g x)^2-1)/5) := by
  calc
    w g x - stepSize g - (A g + B g*((w g x)^2-1)/5) = (1-x)*g^1*(17/500 + 283/300*(3/5-g) + 14/45*g^2 + 131/3375*g^3 + 23/675*(3/5-g)*g^3 + 1/135*(3/5-g)*g^4)
      + x*(2/5 + 177/500*g^1 + 41/100*(3/5-g)*g^1 + 2426/5625*g^3 + 74/3375*(3/5-g)*g^3 + 11/225*(3/5-g)*g^4 + 1/135*(3/5-g)*g^5)
      + x*(1-x)*((1+g/3)^2*(2/5+(3/5-g))*(4/5+(3/5-g)/3)/5) := by
      simp only [A, B, E, F, G, w, u, stepSize, both]
      ring
    _ ≥ 0 := by positivity

theorem singleNextToEnd (g x : K) (hg : 0 ≤ g) (hc : 0 ≤ 3/5 - g)
    (hx : 0 ≤ x) (ht : 0 ≤ 1 - x) :
    0 ≤ w g x - stepSize g - (A g + B g*(w g x*u g x-1)/5) := by
  calc
    w g x - stepSize g - (A g + B g*(w g x*u g x-1)/5) = (1-x)*g^1*(5041/62500 + 1021/2500*(3/5-g)^1 + 542/1125*(3/5-g)^2 + 2/675*g*(3/5-g)^2 + 2/27*g*(3/5-g)^3 + 1/90*(3/5-g)^5)
      + x*(2/5 + 87/500*g^1 + 113/300*(3/5-g)*g^1 + 6733/11250*g^3 + 17/6750*(3/5-g)*g^3 + 89/1350*(3/5-g)*g^4 + 1/90*(3/5-g)*g^5)
      + x*(1-x)*((1+g/3)^2*(2/5+(3/5-g))*(4/5+(3/5-g)/3)/5) := by
      simp only [A, B, E, F, G, w, u, stepSize, both]
      ring
    _ ≥ 0 := by positivity

theorem singleEnd (g x : K) (hg : 0 ≤ g) (hc : 0 ≤ 3/5 - g)
    (hx : 0 ≤ x) (ht : 0 ≤ 1 - x) :
    0 ≤ u g x - stepSize g - (E g + F g*(w g x*u g x-1)/5) := by
  calc
    u g x - stepSize g - (E g + F g*(w g x*u g x-1)/5) = (1-x)*g^1*(5687/31250 + 721/7500*g + 643/375*(3/5-g)^2 + 67/75*(3/5-g)^3 + 1/15*g*(3/5-g)^3 + 1/10*(3/5-g)^5)
      + x*(2/5 + 77/500*g^1 + 973/300*(3/5-g)*g^1 + 38/15*g^3 + 2/3*(3/5-g)*g^3 + 1/150*g^5 + 1/10*(3/5-g)*g^5)
      + x*(1-x)*((1-g)^2*(2+(1-g)^2)/15) := by
      simp only [A, B, E, F, G, w, u, stepSize, both]
      ring
    _ ≥ 0 := by positivity

theorem twoInterior (g x : K) (hg : 0 ≤ g) (hc : 0 ≤ 3/5 - g)
    (hx : 0 ≤ x) (ht : 0 ≤ 1 - x) :
    0 ≤ (w g x-stepSize g)^2 - (A g*A g + both (A g) (B g) (A g) (B g)*((w g x)^2-1)) := by
  calc
    (w g x-stepSize g)^2 - (A g*A g + both (A g) (B g) (A g) (B g)*((w g x)^2-1)) = g^2*(17/150 + 42209/150000*g^1 + 384373/270000*(3/5-g)*g^1 + 4/45*(3/5-g)*g^2 + 56/405*g^4 + 5753/151875*g^5 + 83/10125*(3/5-g)*g^5 + 11/2025*(3/5-g)*g^6 + 1/1215*(3/5-g)*g^7)
      + x^1*g^1*(32/15 + 19/10*g^1 + 68/135*(3/5-g)*g^1 + 8/27*(3/5-g)*g^2 + 16/81*g^4 + 11696/151875*g^5 + 268/30375*(3/5-g)*g^5 + 56/6075*(3/5-g)*g^6 + 2/1215*(3/5-g)*g^7)
      + x^2*g^1*(382/375 + 2/25*(3/5-g) + 28/135*(3/5-g)*g^1 + 8/135*g^3 + 1981/50625*g^4 + 19/30375*(3/5-g)*g^4 + 23/6075*(3/5-g)*g^5 + 1/1215*(3/5-g)*g^6) := by
      simp only [A, B, E, F, G, w, u, stepSize, both]
      ring
    _ ≥ 0 := by positivity

theorem twoMixed (g x : K) (hg : 0 ≤ g) (hc : 0 ≤ 3/5 - g)
    (hx : 0 ≤ x) (ht : 0 ≤ 1 - x) :
    0 ≤ (w g x-stepSize g)*(u g x-stepSize g) - (A g*E g + both (A g) (B g) (E g) (F g)*(w g x*u g x-1)) := by
  calc
    (w g x-stepSize g)*(u g x-stepSize g) - (A g*E g + both (A g) (B g) (E g) (F g)*(w g x*u g x-1)) = g^2*(67248973/93750000 + 5475989/14062500*(3/5-g)^1 + 64592863/33750000*(3/5-g)^2 + 131111/93750*g*(3/5-g)^2 + 204487/84375*g*(3/5-g)^3 + 24343/33750*g*(3/5-g)^4 + 623/6750*(3/5-g)^6 + 58/675*(3/5-g)^7 + 1/45*g*(3/5-g)^7)
      + x^1*g^1*(268/75 + 44/15*(3/5-g) + 851/270*(3/5-g)*g^1 + 29459/6750*g^3 + 4247/1350*(3/5-g)*g^3 + 62/135*(3/5-g)*g^4 + 37/90*g^6 + 1/45*g^7 + 1/27*(3/5-g)*g^7)
      + x^2*g^1*(9/25 + 173/45*(3/5-g) + 1739/675*g^2 + 49/45*(3/5-g)*g^2 + 8/27*(3/5-g)*g^3 + 19/135*g^5 + 14/675*g^6 + 2/135*(3/5-g)*g^6) := by
      simp only [A, B, E, F, G, w, u, stepSize, both]
      ring
    _ ≥ 0 := by positivity

end PC90222
#print axioms PC90222.fullExpansion
#print axioms PC90222.positiveWeights
#print axioms PC90222.readingOne
#print axioms PC90222.readingTwo
#print axioms PC90222.strictGain
#print axioms PC90222.interiorWeight
#print axioms PC90222.endWeight
#print axioms PC90222.singleInterior
#print axioms PC90222.singleNextToEnd
#print axioms PC90222.singleEnd
#print axioms PC90222.twoInterior
#print axioms PC90222.twoMixed
