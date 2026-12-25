/-
Rapamycin and late-life days in mice. Exact, finite forms of the price and rounding arguments.
-/
module
public import Init

/-! # Pricing a signed layer and shifting a cap
For N uniform shift positions let the cutoff be q+1-u/N and the horizon m+v/N.
All sums below are on the integer scale, omitting the common divisor N.
-/
public section
namespace Horizon

/-- A price in the interval [h/2,h] gives a lower bound on one signed pair.
The indicator is separate to permit a tagged zero. -/
theorem price (h a x y : Int) (i j : Bool)
    (h₁ : 0 ≤ x) (h₂ : x ≤ h) (h₃ : 0 ≤ y) (h₄ : y ≤ h)
    (ha : a ≤ h) (hb : h ≤ 2*a) (ix : i = false → x = 0) (jy : j = false → y = 0) :
    let f := 2 * min x a - x
    let g := y - 2 * (if j then max y a else 0)
    0 ≤ f ∧ -2*a ≤ g ∧ f+g ≤
      2 * ((if j then 0 else x) - (if i then 0 else y)) - (x-y) := by
  cases i <;> cases j <;> simp_all <;> omega

/-- Count the first r positions of a shift grid. -/
def step (r s : Nat) : Int := if s < r then 1 else 0

/-- Sum over 0 through n-1. -/
def total : Nat → (Nat → Int) → Int
  | 0, _ => 0
  | n+1, f => total n f + f n

theorem stepTotal (n r : Nat) :
    total n (step r) = (min n r : Nat) := by
  induction n with
  | zero => simp [total]
  | succ n ih =>
    rw [total, ih]
    unfold step
    split <;> omega

theorem totalEq {n : Nat} {f g : Nat → Int}
    (h : ∀ i < n, f i = g i) : total n f = total n g := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [total, total, h n (by omega), ih (fun i hi ↦ h i (by omega))]

theorem plusStep (n r : Nat) (a : Int) (hr : r ≤ n) :
    total n (fun s ↦ a + step r s) = (n : Int) * a + r := by
  have aux : ∀ k : Nat, total k (fun s ↦ a + step r s) = (k : Int)*a + total k (step r) := by
    intro k
    induction k with
    | zero => simp [total]
    | succ k ih =>
      rw [total, ih, total, Int.natCast_add, Int.add_mul]
      simp only [Int.natCast_one, Int.one_mul]
      omega
  rw [aux, stepTotal, Nat.min_eq_right hr]

theorem subTotal (n : Nat) (f g : Nat → Int) :
    total n (fun s ↦ f s - g s) = total n f - total n g := by
  induction n with
  | zero => simp [total]
  | succ n ih => rw [total, ih, total, total]; omega

/-- An ordinary clipped duration. -/
def clip (t q h : Int) := min h (max 0 (t-q))

/-- Projection of an integral fixed date t. The same position is used for
the cutoff rounded up on the last n-u shifts and the horizon rounded up
on the first v shifts. The right side is the original duration times n. -/
theorem fixedDate (n u v : Nat) (t q m : Int) (hu : u ≤ n) (hv : v ≤ n) (hm : 0 ≤ m) :
    total n (fun s ↦ clip t (q+1-step u s) (m+step v s)) =
        min ((n : Int)*m+v) (max 0 ((n : Int)*(t-q-1)+u)) := by
  have hn := Int.natCast_nonneg n
  have hz := Int.mul_nonneg hn hm
  have scale : ∀ a b : Int, a+1 ≤ b → (n : Int)*a+n ≤ (n : Int)*b := by
    intro a b h
    have h' := Int.mul_le_mul_of_nonneg_left h hn
    rw [Int.mul_add, Int.mul_one] at h'
    exact h'
  by_cases he : t ≤ q
  · have b := scale (t-q-1) 0 (by omega)
    rw [Int.mul_zero] at b
    rw [totalEq (g := fun s ↦ (0 : Int) + step 0 s) (by
      intro s _
      simp only [clip, step]
      split <;> split <;> omega), plusStep _ _ _ (by omega), Int.mul_zero]
    omega
  by_cases hs : t ≤ q+m
  · have b := scale (t-q-1) m (by omega)
    have hp := Int.mul_nonneg hn (show 0 ≤ t-q-1 by omega)
    rw [totalEq (g := fun s ↦ t-q-1+step u s) (by
      intro s _
      simp only [clip, step]
      split <;> split <;> omega), plusStep _ _ _ hu]
    omega
  by_cases hb : t=q+m+1
  · rw [totalEq (g := fun s ↦ m+step (min u v) s) (by
      intro s _
      simp only [clip, step]
      split <;> split <;> split <;> omega), plusStep _ _ _ (by omega),
      show t-q-1=m by omega]
    omega
  have b := scale m (t-q-1) (by omega)
  rw [totalEq (g := fun s ↦ m+step v s) (by
    intro s _
    simp only [clip, step]
    split <;> split <;> omega), plusStep _ _ _ hv]
  omega

/-- A latent entrant with date t+1-w/n, no later than cutoff plus m.
The two disjunctions encode the corresponding weak comparisons. -/
theorem earlyDate (n u v w : Nat) (t q m : Int) (hu : u ≤ n) (hw : w ≤ n)
    (h₁ : q < t ∨ (q = t ∧ w ≤ u)) (h₂ : t < q+m ∨ (t = q+m ∧ u ≤ w)) :
    total n (fun s ↦ clip (t+1-step w s) (q+1-step u s) (m+step v s)) =
      (n : Int)*(t-q)+u-w := by
  rw [totalEq (g := fun s ↦ (t-q+step u s)-step w s) (by
    intro s _
    simp only [clip, step]
    split <;> split <;> split <;> omega), subTotal n (fun s ↦ t-q+step u s) (step w),
    plusStep _ _ _ hu, stepTotal, Nat.min_eq_right hw]

end Horizon
