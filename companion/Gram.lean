import Transfer
open Matrix
open scoped InnerProductSpace ComplexConjugate

namespace PC5219.Decode
noncomputable section

abbrev V := EuclideanSpace ℂ (Fin 2 × Fin 2)
def flat (A : M) : V := WithLp.toLp 2 (fun ij => A ij.1 ij.2)

theorem inner_flat (A B : M) :
    ⟪flat A,flat B⟫_ℂ = (B * Aᴴ).trace := by
  rw [EuclideanSpace.inner_eq_star_dotProduct]
  simp [dotProduct, flat, Fintype.sum_prod_type, Matrix.trace, Matrix.mul_apply]

theorem letter_unitary (s : ℂ) (hs : s * conj s = 1/2) (d h k : Bool) :
    letter s d h k * (letter s d h k)ᴴ = 1 := by
  have unit : (beta d h * (if k then phase h else 1)) *
      conj (beta d h * (if k then phase h else 1)) = 1 := by
    cases d <;> cases h <;> cases k <;>
      norm_num [beta,phase, map_div₀] <;>
      apply Complex.ext <;> norm_num [Complex.mul_re,Complex.mul_im,Complex.div_re,
        Complex.div_im,Complex.normSq_apply]
  generalize he : (beta d h * (if k then phase h else 1)) = z at unit
  have a : s*z*conj (s*z) = 1/2 := by
    rw [map_mul,show s*z*(conj s*conj z) = (s*conj s)*(z*conj z) by ring,hs,unit,mul_one]
  have aa : s*z*(conj s * conj z) = 1/2 := by rw [← map_mul]; exact a
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [letter,he,Matrix.mul_apply,Fin.sum_univ_two,hs,aa] <;>
    ring

theorem word_unitary (s : ℂ) (hs : s * conj s = 1/2) (d h : Bool) (w : List Bool) :
    word s d h w * (word s d h w)ᴴ = 1 := by
  induction w generalizing h with
  | nil => simp [word]
  | cons k w ih =>
    rw [word, conjTranspose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc (word s d (!h) w),
      ih (!h),Matrix.one_mul,letter_unitary s hs]

theorem sq (A : M) (hA : A*Aᴴ = 1) : ‖flat A‖ = Real.sqrt 2 := by
  have aux := inner_flat A A
  rw [inner_self_eq_norm_sq_to_K, hA, Matrix.trace_one] at aux
  have he : ‖flat A‖ ^ 2 = 2 := by
    apply Complex.ofReal_injective
    simpa using aux
  rw [← he,Real.sqrt_sq (norm_nonneg _)]

theorem overlap (s : ℂ) (hs : s * conj s = 1/2) (d h : Bool)
    (w v : List Bool) (len : w.length = v.length) (hne : w ≠ v) :
    ‖(word s d h w * (word s d h v)ᴴ).trace / 2‖ < 1 := by
  have sn : s ≠ 0 := by intro e; rw [e] at hs; norm_num at hs
  have hA := sq _ (word_unitary s hs d h w)
  have hB := sq _ (word_unitary s hs d h v)
  have na : flat (word s d h w) ≠ 0 := by
    intro he; rw [he,norm_zero] at hA; exact (ne_of_gt (by positivity : Real.sqrt 2 > 0)) hA.symm
  have nb : flat (word s d h v) ≠ 0 := by
    intro he; rw [he,norm_zero] at hB; exact (ne_of_gt (by positivity : Real.sqrt 2 > 0)) hB.symm
  rw [← inner_flat,norm_div,Complex.norm_ofNat,div_lt_iff₀ (by norm_num),one_mul]
  have hh := norm_inner_le_norm (𝕜 := ℂ) (flat (word s d h v)) (flat (word s d h w))
  have hlt := lt_of_le_of_ne hh (by
    intro eq
    obtain ⟨c,_,e⟩ := (norm_inner_eq_norm_iff nb na).mp eq
    apply hne
    apply distinguish s sn d h w v len c
    ext i j
    exact congrArg (fun u : V => u (i,j)) e)
  rw [hA,hB,Real.mul_self_sqrt (by norm_num)] at hlt
  exact hlt

end
end PC5219.Decode
#print axioms PC5219.Decode.overlap
