import Window

open LateWindow

/- The imported theorem requires the same k to work at every threshold. -/
example (n p s : Nat) (hp : p ≤ n) (hs : s ≤ n)
    (x y : Nat → Int)
    (hx : ∀ i j, i ≤ j → j < min p s → x j ≤ x i)
    (hy : ∀ i j, i ≤ j → j < min p s → y i ≤ y j) :
    ∃ k : Nat, (p+s ≤ n+k ∧ k ≤ min p s) ∧
      ∀ (t : Int) (a b : Nat), a ≤ p → b ≤ s →
      (∀ i < min p s, (i < a ↔ t < x i)) →
      (∀ i < min p s, (i < s-b ↔ y i ≤ t)) →
      ranked s a b k = lower n p s a b :=
  simultaneous n p s hp hs x y hx hy

#print axioms LateWindow.lower_of_table
#print axioms LateWindow.finitePrefix
#print axioms LateWindow.simultaneous
#print axioms LateWindow.pooling
#print axioms LateWindow.wholeCount
#print axioms LateWindow.realCount
#print axioms LateWindow.focusCount
#print axioms LateWindow.sortedSwap
