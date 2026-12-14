import Mathlib

/- Projective decoding for the two alternating words of the PC-5219 rule. -/
namespace PC5219.Decode

abbrev G := GaussianInt
abbrev F := ZMod 13
instance : Fact (Nat.Prime 13) := ⟨by decide⟩
def red : G →+* F := Zsqrtd.lift (d := -1) ⟨5, by decide⟩

-- False means a right-moving strip (ancilla v), true a left-moving one (ancilla u).
def an : Bool → Bool → G
  | false, false => ⟨-2,3⟩
  | false, true  => ⟨8,-15⟩
  | true, false  => ⟨3,4⟩
  | true, true   => ⟨3,2⟩
def ad : Bool → Bool → G
  | false, false => ⟨3,-2⟩
  | false, true  => ⟨17,0⟩
  | true, false  => ⟨5,0⟩
  | true, true   => ⟨3,-2⟩
def wn : Bool → G
  | false => ⟨-15,8⟩
  | true => ⟨-35,12⟩
def wd : Bool → G
  | false => ⟨17,0⟩
  | true => ⟨37,0⟩

def b (d h : Bool) := ad d h * wd h
def wt (h k : Bool) := if k then wn h else wd h
def g (d h k : Bool) := an d h * wt h k

def step (d h k : Bool) (p : G × G) : G × G :=
  (b d h * p.1 + g d h k * p.2, b d h * p.1 - g d h k * p.2)

def run (d h : Bool) : List Bool → G × G
  | [] => (1,1)
  | k :: w => step d h k (run d (!h) w)

-- If the just-applied layer has singular numerator, the slope is 1.
def slope (d h k : Bool) : F :=
  if d == h then 1 else if d then (if k then 3 else 4) else (if k then 6 else 3)

def tail (d h : Bool) (w : List Bool) : F :=
  match w with
  | [] => 1
  | k :: _ => slope d h k

theorem table (d h k : Bool) (v : Option Bool) :
    let s := v.elim 1 (slope d (!h))
    red (b d h) + red (g d h k) * s ≠ 0 ∧
    red (b d h) - red (g d h k) * s =
      slope d h k * (red (b d h) + red (g d h k) * s) := by
  revert d h k v
  decide

theorem slope_run (d h : Bool) (w : List Bool) :
    red (run d h w).1 ≠ 0 ∧ red (run d h w).2 = tail d h w * red (run d h w).1 := by
  induction w generalizing h with
  | nil => simp [run,tail]
  | cons k w ih =>
    obtain ⟨hn,hs⟩ := ih (!h)
    have e : w.head?.elim 1 (slope d (!h)) = tail d (!h) w := by cases w <;> rfl
    have hh := table d h k w.head?
    dsimp only at hh
    rw [e] at hh
    simp only [run,step,map_add,map_sub,map_mul,hs,← mul_assoc,← add_mul,← sub_mul]
    rw [hh.2]
    exact ⟨mul_ne_zero hh.1 hn, rfl⟩

def col (p q : G × G) : Prop := p.1*q.2 = q.1*p.2

theorem cancel (d h k l : Bool) (p q : G × G)
    (he : col (step d h k p) (step d h l q)) :
    wt h l * q.2 * p.1 = wt h k * p.2 * q.1 := by
  have hn : 2 * b d h * an d h ≠ 0 := by cases d <;> cases h <;> decide
  apply mul_left_cancel₀ hn
  simp only [col,step,g] at he
  linear_combination -he

theorem separate (d h k l : Bool) (v w : Option Bool)
    (same : v.isSome = w.isSome)
    (eq : red (wt h l) * w.elim 1 (slope d (!h)) =
      red (wt h k) * v.elim 1 (slope d (!h))) : k = l := by
  revert d h k l v w
  decide

theorem injective (d h : Bool) (w v : List Bool) (len : w.length = v.length)
    (he : col (run d h w) (run d h v)) : w = v := by
  induction w generalizing v h with
  | nil => simpa using len.symm
  | cons k w ih =>
    cases v with
    | nil => simp at len
    | cons l v =>
      simp only [List.length_cons,Nat.succ.injEq] at len
      have r := cancel d h k l (run d (!h) w) (run d (!h) v) he
      obtain ⟨nw,sw⟩ := slope_run d (!h) w
      obtain ⟨nv,sv⟩ := slope_run d (!h) v
      have q := congrArg red r
      simp only [map_mul,sw,sv] at q
      have hl : k = l := by
        apply separate d h k l w.head? v.head?
        · cases w <;> cases v <;> simp at len ⊢
        · have et (u : List Bool) : u.head?.elim 1 (slope d (!h)) = tail d (!h) u :=
            by cases u <;> rfl
          rw [et,et]
          apply mul_right_cancel₀ (mul_ne_zero nv nw)
          linear_combination q
      subst l
      have hw : wt h k ≠ 0 := by cases h <;> cases k <;> decide
      apply congrArg (List.cons k)
      apply ih (!h) v len
      unfold col
      apply mul_left_cancel₀ hw
      linear_combination r

end PC5219.Decode
#print axioms PC5219.Decode.injective
