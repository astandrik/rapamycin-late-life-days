import Horizon
open Horizon

/- Match both finite grid identities to explicit shifted clip sums. -/
example (n u v : Nat) (day age base : Int)
    (hu : u ≤ n) (hv : v ≤ n) (hb : 0 ≤ base) :
    total n (fun s ↦ clip day (age+1-step u s) (base+step v s)) =
      min ((n : Int)*base+v) (max 0 ((n : Int)*(day-age-1)+u)) :=
  fixedDate n u v day age base hu hv hb

example (n u v w : Nat) (day age base : Int)
    (hu : u ≤ n) (hw : w ≤ n)
    (he : age < day ∨ (age = day ∧ w ≤ u))
    (hs : day < age+base ∨ (day = age+base ∧ u ≤ w)) :
    total n (fun s ↦ clip (day+1-step w s) (age+1-step u s) (base+step v s)) =
      (n : Int)*(day-age)+u-w :=
  earlyDate n u v w day age base hu hw he hs

#print axioms Horizon.fixedDate
#print axioms Horizon.earlyDate
#print axioms Horizon.price
