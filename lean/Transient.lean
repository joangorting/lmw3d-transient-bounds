/- First part adapted from C5G7-TD RC1, lean/Comparison.lean.
   Copyright (c) 2026 Anders Houlberg. See LICENSE. -/
import Init
namespace TD

/- The scalar carrier is a parameter. Only constructive order and algebra
   rules used by the argument are requested. In particular no decision
   procedure for real inequalities is required. -/
class Scalar (R : Type) extends LE R, LT R, Zero R, OfNat R 1,
    Add R, Mul R, Sub R, Div R where
  refl (x : R) : x ≤ x
  trans {x y z : R} : x ≤ y → y ≤ z → x ≤ z
  weak {x y : R} : x < y → x ≤ y
  closed {x : R} : (∀ e : R, 0 < e → x+x ≤ e) → x ≤ 0
  addMono {a b c d : R} : a ≤ b → c ≤ d → a+c ≤ b+d
  mulMono {x y z : R} : 0 ≤ x → y ≤ z → x*y ≤ x*z
  positive {x y : R} : 0 ≤ x → 0 ≤ y → 0 ≤ x*y
  plus {x y : R} : 0 ≤ x → 0 ≤ y → 0 ≤ x+y
  one : (0 : R) ≤ 1
  add0 (x : R) : x+0=x
  zeroMul (x : R) : 0*x=0
  unit (x : R) : 1*x=x
  comm (x y : R) : x*y=y*x
  assoc (x y z : R) : (x*y)*z=x*(y*z)
  dist (x y z : R) : (x+y)*z=x*z+y*z
  leftDist (x y z : R) : x*(y+z)=x*y+x*z
  subNonneg {x y : R} : y ≤ x → 0 ≤ x-y
  subLe {x y : R} : 0 ≤ y → x-y ≤ x
  subZero {x y : R} : x-y ≤ 0 ↔ x ≤ y
  cancel {x y z : R} : 0 < z → z*x ≤ z*y → x ≤ y
  below {x y z : R} : 0 < z → (x ≤ y/z ↔ z*x ≤ y)

open Scalar
variable {R I : Type} [Scalar R]

def dot (row : List (R × I)) (x : I → R) : R :=
  match row with
  | [] => 0
  | (a,i)::r => a*x i + dot r x

theorem dotMono (r : List (R × I)) (x y : I → R)
    (pos : ∀ a ∈ r, 0 ≤ a.1) (h : ∀ i, x i ≤ y i) : dot r x ≤ dot r y := by
  induction r with
  | nil => exact refl _
  | cons a r ih =>
    cases a with
    | mk c i =>
      exact addMono (mulMono (pos (c,i) (.head _)) (h i))
        (ih fun a ha => pos a (.tail _ ha))

theorem dotScale (r : List (R × I)) (x : I → R) (u : R) :
    dot r (fun i => x i*u) = dot r x*u := by
  induction r with
  | nil => exact (zeroMul u).symm
  | cons a r ih =>
    cases a with
    | mk c i =>
      simp only [dot, ih, dist, assoc]

theorem dotCap (r : List (R × I)) (x : I → R) (u : R)
    (pos : ∀ a ∈ r, 0 ≤ a.1) (h : ∀ i, x i ≤ u) :
    dot r x ≤ dot r (fun _ => 1)*u := by
  rw [← dotScale]
  exact dotMono r _ _ pos (fun i => by rw [unit]; exact h i)

/- D is a derivative on the current smooth piece. This one-sided uniform
   Taylor remainder is the only regularity needed for an upper comparison. -/
def Modulus (domain : R → Prop) (x D : R → I → R) : Prop :=
  ∀ ε : R, 0 < ε → ∃ δ : R, 0 < δ ∧
    ∀ t h : R, domain t → domain (t+h) → 0 ≤ h → h ≤ δ →
      ∀ i, x (t+h) i ≤ x t i + h*D t i + h*ε

/- A small Euler step has nonnegative rows of mass at most 1+d.
   d can be K h for K ≥ 1 and K above the row sums of A. -/
def MetzlerStep (A : R → (I → R) → I → R) (t h d : R) : Prop :=
  ∀ i, ∃ r : List (R × I), (∀ a ∈ r, 0 ≤ a.1) ∧
    dot r (fun _ => 1) ≤ 1+d ∧ ∀ v, v i+h*A t v i = dot r v

inductive Walk (domain : R → Prop) (A : R → (I → R) → I → R)
    (δ start : R) : R → R → Prop where
  | beginAt : Walk domain A δ start start 0
  | step {t u h d : R} : Walk domain A δ start t u →
      domain t → domain (t+h) → 0 ≤ h → h ≤ δ → h ≤ d →
      0 ≤ u → u ≤ 1 → MetzlerStep A t h d →
      Walk domain A δ start (t+h) (u+d+d)

theorem eulerPolygon {domain : R → Prop} {A : R → (I → R) → I → R}
    {x D : R → I → R} {ε δ a b v : R} (pe : 0 < ε)
    (diff : ∀ t h : R, domain t → domain (t+h) → 0 ≤ h → h ≤ δ →
      ∀ i, x (t+h) i ≤ x t i + h*D t i + h*ε)
    (ineq : ∀ t, domain t → ∀ i, D t i ≤ A t (x t) i)
    (initial : ∀ i, x a i ≤ 0) (mesh : Walk domain A δ a b v) :
    ∀ i, x b i ≤ v*ε := by
  induction mesh with
  | beginAt => rw [zeroMul]; exact initial
  | @step t u h d _ here there ph small hd pu cap met ih =>
    intro i
    obtain ⟨row,pos,mass,act⟩ := met i
    have hu := weak pe
    have up := positive pu hu
    have bd := dotCap row (x t) (u*ε) pos ih
    have hmass : dot row (fun _ => 1)*(u*ε) ≤ (1+d)*(u*ε) := by
      rw [comm, comm (1+d)]
      exact mulMono up mass
    have grow : (1+d)*(u*ε) ≤ u*ε+d*ε := by
      rw [dist, unit]
      apply addMono (refl _)
      apply mulMono (trans ph hd)
      rw [comm]
      have m := mulMono hu cap
      rw [comm ε (1:R), unit] at m
      exact m
    have dir := addMono (refl (x t i)) (mulMono ph (ineq t here i))
    rw [act] at dir
    have last : h*ε ≤ d*ε := by rw [comm, comm d]; exact mulMono hu hd
    rw [dist, dist]
    exact trans (diff t h here there ph small i)
      (addMono (trans dir (trans bd (trans hmass grow))) last)

/- The grid hypothesis concerns only the operator, interval and scalar
   arithmetic. It has no reference to either solution or its derivative. -/
def Short (domain : R → Prop) (A : R → (I → R) → I → R) (a b : R) : Prop :=
  ∀ δ : R, 0 < δ → ∃ v, Walk domain A δ a b v ∧ v+v ≤ 1

inductive Cover (domain : R → Prop) (A : R → (I → R) → I → R) (a : R) : R → Prop where
  | start : Cover domain A a a
  | append {b c} : Cover domain A a b → Short domain A b c → Cover domain A a c

theorem continuousComparison {domain : R → Prop} {A : R → (I → R) → I → R}
    {x D : R → I → R} {a : R}
    (fine : ∀ t, domain t → Cover domain A a t)
    (smooth : Modulus domain x D)
    (ineq : ∀ t, domain t → ∀ i, D t i ≤ A t (x t) i)
    (initial : ∀ i, x a i ≤ 0) :
    ∀ t, domain t → ∀ i, x t i ≤ 0 := by
  intro t ht
  have cv := fine t ht
  clear ht
  induction cv with
  | start => exact initial
  | append _ short ih =>
    intro i
    apply closed
    intro ε pe
    obtain ⟨δ,pδ,diff⟩ := smooth ε pe
    obtain ⟨v,path,cap⟩ := short δ pδ
    have bd := eulerPolygon pe diff ineq ih path i
    have m := mulMono (weak pe) cap
    rw [comm ε (v+v), comm ε (1:R), unit, dist] at m
    exact trans (addMono bd bd) m

/- Normalized Bernstein evaluation via the de Casteljau recurrence. -/
def bern (s : R) : Nat → (Nat → R) → R
  | 0, c => c 0
  | n+1, c => (1-s)*bern s n c + s*bern s n (fun j => c (j+1))

theorem bernMono (s : R) (hs : 0 ≤ s) (ht : s ≤ 1) (n : Nat)
    (x y : Nat → R) (h : ∀ j, j ≤ n → x j ≤ y j) :
    bern s n x ≤ bern s n y := by
  induction n generalizing x y with
  | zero => exact h 0 (Nat.le_refl _)
  | succ n ih =>
    rw [bern, bern]
    exact addMono (mulMono (subNonneg ht)
      (ih x y (fun j hj => h j (Nat.le_succ_of_le hj))))
      (mulMono hs (ih _ _ (fun j hj => h (j+1) (Nat.succ_le_succ hj))))

theorem bernScale (s k : R) (n : Nat) (x : Nat → R) :
    bern s n (fun i => x i*k) = bern s n x*k := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih =>
    rw [bern, bern, ih, ih (fun i => x (i+1)), dist, assoc, assoc]

/- For L = 1-b(t), b' = ε, the lower gap L y-X has defect
   L(y'-Ay)-εy. The upper gap X-y/L has defect
   (L(Ay-y')-εy)/L². Use den = 1 or L² respectively. -/
theorem barrier {b ε y r den d a : R} (hb : 0 ≤ b) (hh : b ≤ 1)
    (pe : 0 ≤ ε) (py : 0 ≤ y) (res : r ≤ y*ε) (pd : 0 < den)
    (identity : den*(d-a) = (1-b)*r-y*ε) : d ≤ a := by
  have h := mulMono (subNonneg hh) res
  have h' := mulMono (positive py pe) (subLe (x:=(1:R)) hb)
  rw [comm _ (1-b), comm _ (1:R), unit] at h'
  apply subZero.mp
  apply cancel pd
  rw [identity, comm den 0, zeroMul]
  exact subZero.mpr (trans h h')

theorem rationalEnvelope {b x y : R} (p : 0 < 1-b)
    (low : (1-b)*y-x ≤ 0) (high : x-y/(1-b) ≤ 0) :
    (1-b)*y ≤ x ∧ x ≤ y/(1-b) ∧ (1-b)*x ≤ y :=
  ⟨subZero.mp low, subZero.mp high, (below p).mp (subZero.mp high)⟩

theorem compareGap {domain : R → Prop} {A : R → (I → R) → I → R}
    {x D y r den : R → I → R} {b : R → R} {ε a : R}
    (fine : ∀ t, domain t → Cover domain A a t)
    (smooth : Modulus domain x D)
    (initial : ∀ i, x a i ≤ 0)
    (pe : 0 ≤ ε)
    (budget : ∀ t, domain t → 0 ≤ b t ∧ b t ≤ 1)
    (controls : ∀ t, domain t → ∀ i, 0 ≤ y t i ∧ r t i ≤ y t i*ε ∧ 0 < den t i)
    (identity : ∀ t, domain t → ∀ i,
      den t i*(D t i-A t (x t) i) = (1-b t)*r t i-y t i*ε) :
    ∀ t, domain t → ∀ i, x t i ≤ 0 := by
  apply continuousComparison fine smooth _ initial
  intro t ht i
  obtain ⟨pb,hb⟩ := budget t ht
  obtain ⟨py,res,pd⟩ := controls t ht i
  exact barrier pb hb pe py res pd (identity t ht i)


/- Short intervals use twice the accumulated step bound ≤ 1. This
   strengthens the estimate so that the scalar model can also be discrete. -/
instance integerScalar : Scalar Int where
  refl _ := Int.le_refl _
  trans := Int.le_trans
  weak := Int.le_of_lt
  closed h := by have hx := h 1 (by decide); omega
  addMono := Int.add_le_add
  mulMono h k := Int.mul_le_mul_of_nonneg_left k h
  positive := Int.mul_nonneg
  plus := Int.add_nonneg
  one := by decide
  add0 := Int.add_zero
  zeroMul := Int.zero_mul
  unit := Int.one_mul
  comm := Int.mul_comm
  assoc := Int.mul_assoc
  dist := Int.add_mul
  leftDist := Int.mul_add
  subNonneg h := Int.sub_nonneg_of_le h
  subLe h := Int.sub_le_self _ h
  subZero := by
    intro x y
    constructor
    · intro h
      simpa only [Int.sub_add_cancel, Int.zero_add] using Int.add_le_add_right h y
    · intro h
      simpa only [Int.sub_self] using Int.sub_le_sub_right h y
  cancel p h := Int.le_of_mul_le_mul_left h p
  below {x y z} p := by rw [Int.le_ediv_iff_mul_le p, Int.mul_comm x z]

theorem residualSeven (s k : R) (hs : 0 ≤ s) (ht : s ≤ 1) (r y : Nat → R)
    (coeff : ∀ j, j ≤ 7 → r j ≤ y j*k) :
    bern s 7 r ≤ bern s 7 y*k := by
  rw [← bernScale]
  exact bernMono s hs ht 7 r _ coeff

/- Homogeneous de Casteljau evaluation at u/v, denominator v^n. -/
def scaled (u v : Int) : Nat → (Nat → Int) → Int
  | 0, c => c 0
  | n+1, c => (v-u)*scaled u v n c + u*scaled u v n (fun j => c (j+1))

theorem rationalResidual {u v : Int} (hu : 0 ≤ u) (hv : u ≤ v)
    (k : Int) (n : Nat) (r y : Nat → Int) (h : ∀ i, i ≤ n → r i ≤ y i*k) :
    scaled u v n r ≤ scaled u v n y*k := by
  induction n generalizing r y with
  | zero => exact h 0 (Nat.le_refl _)
  | succ n ih =>
    rw [scaled, scaled, Int.add_mul, Int.mul_assoc, Int.mul_assoc u]
    exact Int.add_le_add (Int.mul_le_mul_of_nonneg_left
      (ih r y (fun i hi => h i (Nat.le_succ_of_le hi))) (by omega))
      (Int.mul_le_mul_of_nonneg_left
      (ih _ _ (fun i hi => h (i+1) (Nat.succ_le_succ hi))) hu)

/- The order of operators allows production as well as loss to change.
   In particular the off-diagonal entries going to the delayed states
   can increase under withdrawal. -/
theorem orderedSystems {dom : R → Prop} {A B : R → (I → R) → I → R}
    {x y : R → I → R} {a : R}
    (anti : ∀ {p q : R}, p ≤ q → ∀ u, u-q ≤ u-p)
    (linear : ∀ t u v i, A t u i - A t v i = A t (fun j => u j-v j) i)
    (order : ∀ t, dom t → ∀ v, (∀ i, 0 ≤ v i) → ∀ i, A t v i ≤ B t v i)
    (fine : ∀ t, dom t → Cover dom A a t)
    (smooth : Modulus dom (fun t i => x t i-y t i)
      (fun t i => A t (x t) i - B t (y t) i))
    (initial : ∀ i, x a i ≤ y a i) (pos : ∀ t, dom t → ∀ i, 0 ≤ y t i) :
    ∀ t, dom t → ∀ i, x t i ≤ y t i := by
  have cmp := continuousComparison fine smooth (by
    intro t ht i
    rw [← linear]
    exact anti (order t ht (y t) (pos t ht) i) _) (fun i => subZero.mpr (initial i))
  exact fun t ht i => subZero.mp (cmp t ht i)

theorem speedOrder {slow fast t : R} (h : slow ≤ fast) (pt : 0 ≤ t)
    (clip : R → R) (mono : ∀ {a b}, a ≤ b → clip a ≤ clip b) :
    clip (t*slow) ≤ clip (t*fast) := mono (mulMono pt h)

theorem positivePath {dom : R → Prop} {A : R → (I → R) → I → R}
    {x : R → I → R} {a : R}
    (linear : ∀ t u i, 0 - A t u i = A t (fun j => 0-u j) i)
    (fine : ∀ t, dom t → Cover dom A a t)
    (smooth : Modulus dom (fun t i => 0-x t i) (fun t i => 0-A t (x t) i))
    (initial : ∀ i, 0 ≤ x a i) : ∀ t, dom t → ∀ i, 0 ≤ x t i := by
  have h := continuousComparison fine smooth (by
    intro t _ i
    rw [linear]
    exact refl _) (fun i => subZero.mpr (initial i))
  exact fun t ht i => subZero.mp (h t ht i)

/- Glue the polynomial bound directly to the differential comparison.
   Both signs use degree-seven controls. The hypotheses identify the
   elevated path and the residual after clearing the barrier denominator. -/
theorem polynomialGap {dom : R → Prop} {A : R → (I → R) → I → R}
    {x D den : R → I → R} {b : R → R} {ε a : R}
    (fine : ∀ t, dom t → Cover dom A a t)
    (smooth : Modulus dom x D)
    (initial : ∀ i, x a i ≤ 0) (pe : 0 ≤ ε)
    (budget : ∀ t, dom t → 0 ≤ b t ∧ b t ≤ 1)
    (unitTime : ∀ t, dom t → 0 ≤ t ∧ t ≤ 1)
    (r y : I → Nat → R)
    (coeff : ∀ i j, j ≤ 7 → r i j ≤ y i j*ε)
    (pos : ∀ t, dom t → ∀ i, 0 ≤ bern t 7 (y i) ∧ 0 < den t i)
    (eqn : ∀ t, dom t → ∀ i, den t i*(D t i-A t (x t) i) =
      (1-b t)*bern t 7 (r i)-bern t 7 (y i)*ε) :
    ∀ t, dom t → ∀ i, x t i ≤ 0 := by
  apply compareGap (y:=fun t i => bern t 7 (y i)) (r:=fun t i => bern t 7 (r i))
    fine smooth initial pe budget _ eqn
  intro t ht i
  exact ⟨(pos t ht i).1, residualSeven t ε (unitTime t ht).1
    (unitTime t ht).2 _ _ (coeff i), (pos t ht i).2⟩

theorem orderedPower (lower upper : List (R × I)) (x y : I → R)
    (weights : ∀ w ∈ lower, 0 ≤ w.1)
    (increase : ∀ z, (∀ i, 0 ≤ z i) → dot lower z ≤ dot upper z)
    (order : ∀ i, x i ≤ y i) (positiveY : ∀ i, 0 ≤ y i) :
    dot lower x ≤ dot upper y :=
  trans (dotMono lower x y weights order) (increase y positiveY)

#print axioms polynomialGap
#print axioms orderedPower

#print axioms integerScalar
#print axioms compareGap
#print axioms rationalResidual
#print axioms orderedSystems
#print axioms positivePath
/- Checked decimal summaries. All interval endpoints here are integers. -/
theorem peak0 :
    0 < 16732774503 ∧ 16732774503 ≤ 16733557550 ∧ 16733557550 < 16732774503+10000000 ∧
    0 < 1004042448197 ∧ 1004042448197 ≤ 1004042448202 ∧ 1004042448202 < 1004042448197+10 ∧ 61046200 < 1000000000 := by decide +kernel
theorem peak1 :
    0 < 17004051754 ∧ 17004051754 ≤ 17004866842 ∧ 17004866842 < 17004051754+10000000 ∧
    0 < 1000375177079 ∧ 1000375177079 ≤ 1000375177084 ∧ 1000375177084 < 1000375177079+10 ∧ 63580556 < 1000000000 := by decide +kernel
theorem peak2 :
    0 < 16208470136 ∧ 16208470136 ≤ 16209221545 ∧ 16209221545 < 16208470136+10000000 ∧
    0 < 1000933595105 ∧ 1000933595105 ≤ 1000933595110 ∧ 1000933595110 < 1000933595105+10 ∧ 64110828 < 1000000000 := by decide +kernel
theorem peak3 :
    0 < 16644320205 ∧ 16644320205 ≤ 16645158684 ∧ 16645158684 < 16644320205+10000000 ∧
    0 < 999540787095 ∧ 999540787095 ≤ 999540787100 ∧ 999540787100 < 999540787095+10 ∧ 69906288 < 1000000000 := by decide +kernel
theorem peak4 :
    0 < 17053555607 ∧ 17053555607 ≤ 17054481748 ∧ 17054481748 < 17053555607+10000000 ∧
    0 < 999540787095 ∧ 999540787095 ≤ 999540787100 ∧ 999540787100 < 999540787095+10 ∧ 72885893 < 1000000000 := by decide +kernel
theorem peak5 :
    0 < 17044691246 ∧ 17044691246 ≤ 17045616530 ∧ 17045616530 < 17044691246+10000000 ∧
    0 < 999540787095 ∧ 999540787095 ≤ 999540787100 ∧ 999540787100 < 999540787095+10 ∧ 72870732 < 1000000000 := by decide +kernel
theorem peak6 :
    0 < 16343951665 ∧ 16343951665 ≤ 16344805268 ∧ 16344805268 < 16343951665+10000000 ∧
    0 < 999540787095 ∧ 999540787095 ≤ 999540787100 ∧ 999540787100 < 999540787095+10 ∧ 72782369 < 1000000000 := by decide +kernel
theorem peak7 :
    0 < 17793935351 ∧ 17793935351 ≤ 17794930365 ∧ 17794930365 < 17793935351+10000000 ∧
    0 < 999540787095 ∧ 999540787095 ≤ 999540787100 ∧ 999540787100 < 999540787095+10 ∧ 72643560 < 1000000000 := by decide +kernel
theorem criticality :
    999160000000 ≤ 999540787095 ∧ 999540787100 ≤ 1000160000000 := by decide +kernel
theorem checkpoint5 :
    (1000-10)*1690*10000000000 ≤ 1500000*11260993087 ∧ 11260993087 ≤ 11261139035 ∧
    1500000*11261139035 ≤ (1000+10)*1690*10000000000 := by decide +kernel
theorem checkpoint10 :
    (1000-6)*2010*10000000000 ≤ 1500000*13374126172 ∧ 13374126172 ≤ 13374462649 ∧
    1500000*13374462649 ≤ (1000+6)*2010*10000000000 := by decide +kernel
theorem checkpoint20 :
    (1000-6)*2565*10000000000 ≤ 1500000*17026279846 ∧ 17026279846 ≤ 17027168561 ∧
    1500000*17027168561 ≤ (1000+6)*2565*10000000000 := by decide +kernel
theorem checkpoint30 :
    (1000-6)*2056*10000000000 ≤ 1500000*13647304648 ∧ 13647304648 ≤ 13648370496 ∧
    1500000*13648370496 ≤ (1000+6)*2056*10000000000 := by decide +kernel
theorem checkpoint40 :
    (1000-6)*1213*10000000000 ≤ 1500000*8062303753 ∧ 8062303753 ≤ 8063119286 ∧
    1500000*8063119286 ≤ (1000+6)*1213*10000000000 := by decide +kernel
theorem checkpoint50 :
    (1000-6)*754*10000000000 ≤ 1500000*5013241723 ∧ 5013241723 ≤ 5013863273 ∧
    1500000*5013863273 ≤ (1000+6)*754*10000000000 := by decide +kernel
theorem checkpoint60 :
    (1000-6)*579*10000000000 ≤ 1500000*3849781341 ∧ 3849781341 ≤ 3850342902 ∧
    1500000*3850342902 ≤ (1000+6)*579*10000000000 := by decide +kernel
theorem wideFamily :
    16343951665 ≤ 17053555607 ∧ 17054481748 ≤ 17794930365 ∧ 17794930365 ≤ 16343951665+2000000000 := by decide +kernel
theorem durationHull :
    17044691246 ≤ 17054481748 ∧ 17054481748 < 17044691246+100000000 := by decide +kernel
theorem cusping :
    0 < 844334062 ∧ 844334062 ≤ 846011612 ∧ 0 < 408396923 ∧ 408396923 ≤ 410161543 ∧
    482732*846011612 ≤ 1000000*408396923 ∧ 1000000*410161543 ≤ 485782*844334062 ∧ 485782 < 1000000 := by decide +kernel
end TD
