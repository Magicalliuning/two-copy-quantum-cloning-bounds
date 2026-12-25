import Mathlib

namespace AverageCut

theorem short (x y a b c : ℝ) (ha : 0 < a) (hb : b^2 + a*c ≤ 5*a) :
    -a*x^2 + 2*b*x*y + c*y^2 ≤ 5*y^2 := by
  apply le_of_mul_le_mul_left _ ha
  nlinarith only [mul_le_mul_of_nonneg_right hb (sq_nonneg y), sq_nonneg (a*x-b*y)]

theorem splitdet (p k z v : ℝ) (h : v^2 + z^2 = 1) :
    ((p+k)*v)^2 + (k-(p+k)*z)*(-k-(p+k)*z) = p*(p+2*k) := by
  linear_combination (p+k)^2 * h

theorem local_cost (p z s : ℝ) (hp : 0 < p) (hz : z ≤ s)
    (h : p*(p+2*(5/8)) ≤ 5*((5/8)-(p+5/8)*s)) :
    0 < (5/8)-(p+5/8)*z ∧
    p*(p+2*(5/8)) ≤ 5*((5/8)-(p+5/8)*z) := by
  constructor <;> nlinarith

theorem linpart (a b t : ℝ) :
    -2*a^2+b^2-2*t*a = (b-a)^2+(b-a-t)^2-(2*a-b+t)^2 := by ring

theorem charge (d u z : ℝ) :
    (4*d+29/5)*u^2 + 49/5*u*z + (6+2/d)*z^2 ≤
    (4*d+103/10)*u^2 + (6+2/d+2401/450)*z^2 := by
  linarith only [sq_nonneg (45*u-49*z)]

theorem first (d h : ℝ) (hd : 2 ≤ d) (hh : h ≤ 8/13) :
    4*h*(4*d+103/10) ≤ (2255/100)*((80*d+206)/183) := by
  nlinarith

theorem second (d h : ℝ) (hd : 2 ≤ d) (hh : h ≤ 8/13) :
    2*h*(d*(6+2/d+2401/450)-1) ≤ 730/100*d*((80*d+206)/183) := by
  have hd' : 0 < d := by linarith
  rw [show d*(6+2/d+2401/450)-1 = d*(6+2401/450)+1 by field_simp; ring]
  nlinarith [sq_nonneg (d-2)]

theorem gamma (d s : ℝ) (hd : d = 2 ∨ 3 ≤ d) (hs : 2*d+1 < s)
    (hl : 5197/1000 < s) :
    8*d ≤ 191/100*((80*d+206)/183)*(s-1) := by
  rcases hd with h|h
  · subst d
    linarith
  · nlinarith [sq_nonneg (d-3)]

theorem curve (a b : ℝ) (ha : 0 ≤ a) (hb : b ≤ 1) (hab : a ≤ b) :
    a^2*(3-2*a) ≤ b^2*(3-2*b) := by
  have eq : b^2*(3-2*b)-a^2*(3-2*a) =
        (b-a)*(2*a*(1-a)+2*b*(1-b)+a*(1-b)+b*(1-a)) := by ring
  apply sub_nonneg.mp
  rw [eq]
  have h : 0 ≤ b := by linarith
  have k : 0 ≤ 1-b := by linarith
  have k' : 0 ≤ 1-a := by linarith
  have p : 0 ≤ b-a := by linarith
  positivity

#print axioms short
#print axioms splitdet
#print axioms local_cost
#print axioms linpart
#print axioms charge
#print axioms first
#print axioms second
#print axioms gamma
#print axioms curve

end AverageCut
