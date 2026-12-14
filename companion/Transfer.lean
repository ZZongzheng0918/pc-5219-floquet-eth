import Decode

namespace PC5219.Decode
open Matrix
noncomputable section

abbrev embed := GaussianInt.toComplex
abbrev M := Matrix (Fin 2) (Fin 2) ℂ

def beta : Bool → Bool → ℂ
  | false, false => (-12 + 5 * Complex.I) / 13
  | false, true => (8 - 15 * Complex.I) / 17
  | true, false => (3 + 4 * Complex.I) / 5
  | true, true => (5 + 12 * Complex.I) / 13

def phase (h : Bool) : ℂ :=
  if h then (-35+12*Complex.I)/37 else (-15+8*Complex.I)/17

theorem coeff (d h k : Bool) :
    embed (g d h k) = embed (b d h) * (beta d h * (if k then phase h else 1)) := by
  change ((g d h k : G) : ℂ) = ((b d h : G) : ℂ) * _
  unfold g b
  rw [GaussianInt.toComplex_mul,GaussianInt.toComplex_mul]
  cases d <;> cases h <;> cases k <;>
    norm_num [an,ad,wn,wd,wt,beta,phase,GaussianInt.toComplex_def'] <;>
    apply Complex.ext <;> norm_num [Complex.mul_re, Complex.mul_im,Complex.div_re,
      Complex.div_im, Complex.normSq_apply]

-- The scalar s can be 1/sqrt 2. The implication holds for any nonzero s.
def letter (s : ℂ) (d h k : Bool) : M :=
  let t := beta d h * (if k then phase h else 1)
  !![s,s*t;s,-(s*t)]

def word (s : ℂ) (d h : Bool) : List Bool → M
  | [] => 1
  | k :: w => letter s d h k * word s d (!h) w

def vec (p : G × G) : Fin 2 → ℂ := ![embed p.1,embed p.2]

theorem scale (s : ℂ) (hs : s ≠ 0) (d h : Bool) (w : List Bool) :
    ∃ c : ℂ, c ≠ 0 ∧ word s d h w *ᵥ ![1,1] = c • vec (run d h w) := by
  induction w generalizing h with
  | nil =>
    refine ⟨1,one_ne_zero,?_⟩
    simp [word,run,vec]
  | cons k w ih =>
    obtain ⟨c,hc,he⟩ := ih (!h)
    have hn : b d h ≠ 0 := by cases d <;> cases h <;> decide
    have en : embed (b d h) ≠ 0 :=
      fun eq => hn (GaussianInt.toComplex_injective (eq.trans (map_zero embed).symm))
    refine ⟨s*c / embed (b d h),div_ne_zero (mul_ne_zero hs hc) en,?_⟩
    rw [word,← mulVec_mulVec,he,run]
    funext i
    fin_cases i <;> cases k <;>
      simp [vec,letter,step, Matrix.mulVec, dotProduct, Fin.sum_univ_two, coeff] <;>
      field_simp <;> ring

theorem distinguish (s : ℂ) (hs : s ≠ 0) (d h : Bool) (w v : List Bool)
    (len : w.length = v.length) (c : ℂ)
    (eq : word s d h w = c • word s d h v) : w = v := by
  obtain ⟨a,ha,ea⟩ := scale s hs d h w
  obtain ⟨b',_,eb⟩ := scale s hs d h v
  rw [eq,smul_mulVec,eb] at ea
  have e₀ := congrFun ea 0
  have e₁ := congrFun ea 1
  simp [vec] at e₀ e₁
  apply injective d h w v len
  unfold col
  apply GaussianInt.toComplex_injective
  rw [map_mul,map_mul]
  apply mul_left_cancel₀ ha
  change a * (embed _ * embed _) = a * (embed _ * embed _)
  linear_combination (embed (run d h v).1)*e₁ - (embed (run d h v).2)*e₀

end
end PC5219.Decode
#print axioms PC5219.Decode.distinguish
