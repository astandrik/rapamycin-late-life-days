/-
Rapamycin and late-life days in mice, 2026. This file contains only finite integer lemmas.
-/
module
public import Init

/-! # Layer bounds and common overlap for finite arrays

Mass is measured on a common integer grid. The positivity tags may include
projected zeros. These lemmas do not assume or verify any particular data table. -/

public section
namespace LateWindow

/-- Lower envelope for one layer. Arguments are total, positivity counts, tail counts. -/
def lower (n p s a b : Int) : Int :=
  max (-b) (max (a - s) (p - n))

/-- The nine cells are non-entry, entry below the layer, and above the layer. -/
theorem lower_of_table (aa ab ac ba bb bc ca cb cc : Int)
    (h₀ : 0 ≤ aa) (h₁ : 0 ≤ ab) (_h₂ : 0 ≤ ac)
    (_h₃ : 0 ≤ ba) (h₄ : 0 ≤ bb) (h₅ : 0 ≤ bc)
    (h₆ : 0 ≤ ca) (_h₇ : 0 ≤ cb) (h₈ : 0 ≤ cc) :
    lower (aa+ab+ac+ba+bb+bc+ca+cb+cc) (ba+bb+bc+ca+cb+cc)
      (ab+ac+bb+bc+cb+cc) (ca+cb+cc) (ac+bc+cc) ≤ ca-ac := by
  unfold lower
  omega

/-- A finite downward-closed predicate is a prefix, including the empty prefix. -/
theorem finitePrefix (P : Nat → Prop) (m : Nat)
    (down : ∀ i j, i ≤ j → j < m → P j → P i) :
    ∃ r ≤ m, ∀ i < m, (i < r ↔ P i) := by
  induction m with
  | zero => exact ⟨0, by omega, fun i hi ↦ by omega⟩
  | succ m ih =>
    by_cases h : P m
    · exact ⟨m+1, by omega, fun i hi ↦
        ⟨fun _ ↦ down i m (by omega) (by omega) h, fun _ ↦ hi⟩⟩
    obtain ⟨r, hr, hp⟩ := ih (fun i j hij hj ↦ down i j hij (by omega))
    refine ⟨r, by omega, fun i hi ↦ ?_⟩
    by_cases he : i = m
    · subst i
      exact ⟨fun h' ↦ by omega, fun h' ↦ False.elim (h h')⟩
    exact hp i (by omega)

/-- Net tail mass from single-entry pairs under the ranked overlap. -/
def ranked (s a b k : Int) : Int :=
  max 0 (a-k) - min b (s-k)

/-- A single overlap attains the envelope for every cut. The X ranks descend,
the Y ranks ascend. a and b are the tail counts among all p and s positives. -/
theorem simultaneous (n p s : Nat) (hp : p ≤ n) (hs : s ≤ n)
    (x y : Nat → Int)
    (hx : ∀ i j, i ≤ j → j < min p s → x j ≤ x i)
    (hy : ∀ i j, i ≤ j → j < min p s → y i ≤ y j) :
    ∃ k : Nat, (p+s ≤ n+k ∧ k ≤ min p s) ∧
      ∀ (t : Int) (a b : Nat), a ≤ p → b ≤ s →
      (∀ i < min p s, (i < a ↔ t < x i)) →
      (∀ i < min p s, (i < s-b ↔ y i ≤ t)) →
      ranked s a b k = lower n p s a b := by
  obtain ⟨r, hr, hm⟩ := finitePrefix (fun i ↦ y i < x i) (min p s)
    (fun i j hij hj h ↦ by
      have hx' := hx i j hij hj
      have hy' := hy i j hij hj
      omega)
  refine ⟨max (p+s-n) r, by omega, ?_⟩
  intro t a b ha hb ax by'
  have hlo : min a (s-b) ≤ r := by
    apply Classical.byContradiction
    intro h
    have hi : r < min p s := by omega
    have h1 := (ax r hi).mp (by omega)
    have h2 := (by' r hi).mp (by omega)
    have h3 := (hm r hi).mpr (by omega)
    omega
  have hhi : r ≤ max a (s-b) := by
    apply Classical.byContradiction
    intro h
    let i := max a (s-b)
    have hi : i < min p s := by unfold i; omega
    have h1 := ax i hi
    have h2 := by' i hi
    have h3 := (hm i hi).mp (by unfold i; omega)
    unfold i at *
    omega
  unfold ranked lower
  omega

/-- Pooling across two equally weighted arms cannot increase the lower envelope. -/
theorem pooling (n p q s a c b : Int) :
    lower (2*n) (p+q) (2*s) (a+c) (2*b) ≤ lower n p s a b + lower n q s c b := by
  unfold lower
  omega

/-- Swapping inverted requirements cannot require more initial mass.
The earlier item makes its own increment available to the later item. -/
theorem sortedSwap (a b x y c : Int) (ha : a ≤ b) (hx : 0 ≤ x) (_hy : 0 ≤ y)
    (first : b ≤ c) (_second : a ≤ c+y) : a ≤ c ∧ b ≤ c+x := by
  omega

/- Scale 23680800. These implications assume the three site bounds.
They do not verify the site search or read any data file. -/

/-- Pooled integer dates. Seven early completions force a strict majority. -/
theorem wholeCount (i j k : Nat) (a b c : Int) (hk : 7 ≤ i+j+k)
    (ha : -1798507425 + 39546936 * (min i 7 : Nat) ≤ a)
    (hb : 1273834575 + 39546936 * (min j 7 : Nat) ≤ b)
    (hc : 272029050 + 39546936 * (min k 7 : Nat) - 23680800 ≤ c) :
    0 < a+b+c := by
  omega

/-- Pooled real completions. Eight early completions force a strict majority. -/
theorem realCount (i j k : Nat) (a b c : Int) (hk : 8 ≤ i+j+k)
    (ha : -1805661000 + 39546936 * (min i 8 : Nat) ≤ a)
    (hb : 1252479150 + 39546936 * (min j 8 : Nat) ≤ b)
    (hc : 254677950 + 39546936 * (min k 8 : Nat) - 17523792 ≤ c) :
    0 < a+b+c := by
  omega

/-- Separate dose marginals. Site inequalities at six or seven early TJL dates. -/
theorem focusCount (a b c : Int)
    (h : (-1783542475+217863360 ≤ a ∧ 1292772975 ≤ b ∧ 273277050 ≤ c) ∨
         (-1790202700+262856880 ≤ a ∧ 1272603150 ≤ b ∧ 255925950 ≤ c)) :
    0 < a+b+c := by
  omega

end LateWindow
