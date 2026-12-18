import Mathlib.Basic.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp

/-!
Algebraic lemmas for the normal flux in an ordinary dielectric.
All complex products are expanded in real coordinates.
-/

namespace ApertureChannels

/-- Squared length of p = M - t + i t, where t is squared radius. -/
def pnorm (M t : ℝ) : ℝ := (M - t)^2 + t^2

def bre (M t : ℝ) : ℝ := (M-t)^2 - t^2 + 2 * (M-t) - 2*M
def bim (M t : ℝ) : ℝ := 2 * (M-t) * t + 2*t

/-- Sharp lower bound used to control the small-radius end of the transport. -/
theorem radial_weight (M t : ℝ) : (M+t)^2 ≤ 5 * pnorm M t := by
  have h : 5 * pnorm M t - (M+t)^2 = (2*M - 3*t)^2 := by
    unfold pnorm
    ring
  linarith [sq_nonneg (2*M - 3*t)]

/-- Imaginary part of B times the conjugate of p. -/
theorem radial_current (M t : ℝ) :
    bim M t * (M-t) - bre M t * t = t * (pnorm M t + 2*M) := by
  unfold pnorm bre bim
  ring

/-- Polar radial component, allowing an arbitrary complex coherent angular profile
A = x + i y and A'' = z + i w. -/
theorem coherent_radial (M t x y z w : ℝ) :
    (bre M t*y + bim M t*x + w) * ((M-t)*x - t*y)
    - (bre M t*x - bim M t*y + z) * ((M-t)*y + t*x)
    = t * (pnorm M t + 2*M) * (x^2+y^2)
      + (M-t)*(w*x-z*y) - t*(z*x+w*y) := by
  unfold pnorm bre bim
  ring

/-- For a single real angular sector the tangential diagonal simplifies. -/
theorem tangential_diagonal (M t x y z : ℝ) :
    (bre M t * 0 + bim M t*x + 0)*y - (bre M t*x - bim M t*0 + z)*0 =
      2*(M+1-t)*t*x*y := by
  unfold bim
  ring

/-- The transverse divergence product rule introduces a real squared Laplacian,
whose imaginary contribution vanishes. -/
theorem divergence_cancellation (a ax ay u v ux uy vx vy fx fy gx gy : ℝ) :
    (ax*v + a*vx)*fx - (ax*u + a*ux)*gx +
    (ay*v + a*vy)*fy - (ay*u + a*uy)*gy =
    ax*(v*fx - u*gx) + ay*(v*fy - u*gy) +
      a*(vx*fx + vy*fy + v*u - ux*gx - uy*gy - u*v) := by
  ring

/-- Quarter-wave transfer with real admittance y. -/
noncomputable def quarter (y : ℝ) (x : ℝ × ℝ) : ℝ × ℝ := (x.2 / y, -y * x.1)

noncomputable def stack (q : ℝ) (x : ℝ × ℝ) : ℕ → ℝ × ℝ
  | 0 => x
  | j + 1 => quarter 1 (quarter q (stack q x j))

/-- Every high-low quarter-wave stack has reciprocal gains in its two states. -/
theorem quarter_stack (q u p : ℝ) (n : ℕ) (hq : 0 < q) :
    stack q (u,p) n = ((-q)^n*u, p/(-q)^n) := by
  induction n with
  | zero => simp [stack]
  | succ n ih =>
    rw [stack, ih, pow_succ]
    apply Prod.ext
    · simp only [quarter, div_one]
      ring
    · simp only [quarter]
      field_simp

/-- The real determinant-one transfer gives an exact imaginary-part identity
for the outgoing load. -/
theorem outgoing_load (a b c d : ℝ) (h : a*d - b*c = 1) :
    (b*c - d*a)/(a^2+c^2) = -1/(a^2+c^2) ∧ 0 < a^2+c^2 := by
  constructor
  · rw [show b*c-d*a = -1 by linarith]
  · by_contra! hn
    have ha : a = 0 := by nlinarith [sq_nonneg a, sq_nonneg c]
    have hc : c = 0 := by nlinarith [sq_nonneg a, sq_nonneg c]
    rw [ha, hc] at h
    norm_num at h

/-- A nonnegative radial barrier and a passive exterior derivative control
the squared denominator of the core continuation. -/
theorem barrier_denominator (a b u v : ℝ) (ha : a ≤ 0) (hu : 0 ≤ u) (hv : 0 ≤ v) :
    (a^2+b^2)*u^2 + v^2 ≤ (a*u-v)^2 + (b*u)^2 := by
  have hn : a*u*v ≤ 0 :=
    mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg ha hu) hv
  linarith

/-- Combining received power and absolute bypass requires a lower bound on
the signed passage valid for each vector. -/
theorem received_to_passage (e P outside passage : ℝ)
    (hnet : 1 - e < P) (hbudget : passage + outside = P)
    (hbypass : outside < e) : 1 - 2*e < passage := by
  linarith

#print axioms radial_weight
#print axioms radial_current
#print axioms coherent_radial
#print axioms tangential_diagonal
#print axioms divergence_cancellation
#print axioms quarter_stack
#print axioms outgoing_load
#print axioms barrier_denominator
#print axioms received_to_passage

end ApertureChannels

namespace DielectricModes

/-- The radial gap count uses a contradiction on the norm of one surviving vector. -/
theorem splitGap (h x r : ℝ) (hh : 0 < h) (hx : 0 < x)
    (inside : r ≤ 2*h*x) (outside : 3*h*x ≤ r) : False := by
  linarith [mul_pos hh hx]

/-- Five nested local cutoffs suppress fourth-order growth of the global inverse. -/
theorem localInverse (x y z w v u C q : ℝ) (hq : 0 ≤ q)
    (a : x ≤ C + q*y) (b : y ≤ C + q*z) (c : z ≤ C + q*w)
    (d : w ≤ C + q*v) (e : v ≤ C + q*u) (f : q^4 * u ≤ C) :
    x ≤ C * (1 + 2*q + q^2 + q^3 + q^4) := by
  have h₁ := mul_le_mul_of_nonneg_left b hq
  have h₂ := mul_le_mul_of_nonneg_left c (pow_nonneg hq 2)
  have h₃ := mul_le_mul_of_nonneg_left d (pow_nonneg hq 3)
  have h₄ := mul_le_mul_of_nonneg_left e (pow_nonneg hq 4)
  have h₅ := mul_le_mul_of_nonneg_left f hq
  linarith only [a, h₁, h₂, h₃, h₄, h₅]

/-- Axial second derivative and Laplacian of the terminal profile on the half ball. -/
theorem terminalSign (x y z : ℝ) (h : 0 < x^2 + y^2 + z^2) :
    let zz := 2*(x^2 + y^2) + 12*z^2
    let lap := 4*z^2 + zz
    (-2)*zz < 0 ∧ lap - 2*zz < 0 := by
  dsimp
  constructor <;> linarith [sq_nonneg z]

/-- Energy-volume transfer with separate finite positive mass and residue norm. -/
theorem transferBound (B W R D v : ℝ) (hD : 0 < D)
    (hB : 0 < B) (mass : W ≤ B*R) (small : R/D < v/B) : W/D < v := by
  apply (div_lt_iff₀ hD).2
  have a := (div_lt_div_iff₀ hD hB).1 small
  linarith

#print axioms splitGap
#print axioms localInverse
#print axioms terminalSign
#print axioms transferBound

end DielectricModes
