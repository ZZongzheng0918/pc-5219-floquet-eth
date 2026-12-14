import Mathlib
open Finset Filter Topology
open scoped InnerProductSpace

namespace PC5219.Sparse

/- F k b bounds the fraction of squared operator norm at weight ≤ k
   in the leading b sites. The light cone inequality is a hypothesis. -/
theorem iterate (F : ℕ → ℕ → ℝ) (g : ℕ → ℝ)
    (gamma : ∀ w, 0 ≤ g w ∧ g w < 1)
    (base : ∀ b, 1 ≤ b → F 0 b = 0)
    (strip : ∀ k w L b : ℕ, Odd w → w + 2 * (w / 2 + 2 * L) < b →
      F (k+1) b ≤ F k w + g w ^ (2*L))
    (k : ℕ) (ε : ℝ) (pos : 0 < ε) :
    ∃ B : ℕ, ∀ b ≥ B, F k b < ε := by
  induction k generalizing ε with
  | zero =>
    exact ⟨1,fun b hb => by rw [base b hb]; exact pos⟩
  | succ k ih =>
    have hp : 0 < ε / 2 := half_pos pos
    obtain ⟨a,ha⟩ := ih _ hp
    let w := 2*a+1
    have hw : Odd w := ⟨a,rfl⟩
    have hlow := ha w (by unfold w; omega)
    have conv := tendsto_pow_atTop_nhds_zero_of_lt_one (gamma w).1 (gamma w).2
    obtain ⟨L,hL⟩ := eventually_atTop.1 (conv.eventually (gt_mem_nhds hp))
    refine ⟨w + 2 * (w / 2 + 2 * L) + 1,fun b hb => ?_⟩
    have small : g w ^ (2*L) < ε/2 := hL (2*L) (by omega)
    exact lt_of_le_of_lt (strip k w L b hw (by omega)) (by linarith)

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/- A collection of p phase-corrected translates, with the same inner
   product with H. The Hilbert space may be a realification. -/
theorem packing {p : ℕ} (hp : 0 < p) (H : E) (hn : ‖H‖ = 1)
    (A : Fin p → E) (a u : ℝ)
    (proj : ∀ i, ⟪A i,H⟫_ℝ = a)
    (diag : ∀ i, ⟪A i,A i⟫_ℝ = a)
    (corr : ∀ i j, i ≠ j → ⟪A i,A j⟫_ℝ ≤ u*a)
    (hu : 0 ≤ u) : a ≤ 1 / (p : ℝ) + u := by
  have pn : 0 < (p : ℝ) := by exact_mod_cast hp
  have an : 0 ≤ a := by
    rw [← diag ⟨0,hp⟩, real_inner_self_eq_norm_sq]; positivity
  have bound (i j : Fin p) : ⟪A i,A j⟫_ℝ ≤ (if i = j then a else 0) + u*a := by
    by_cases e : i = j
    · subst j
      rw [diag,ite_eq_left rfl]
      exact le_add_of_nonneg_right (mul_nonneg hu an)
    · simpa [e] using corr i j e
  have aa : ‖∑ i, A i‖^2 ≤ (p : ℝ) * (a + (p : ℝ) * (u*a)) := by
    rw [← real_inner_self_eq_norm_sq, sum_inner]
    calc
      _ ≤ ∑ i : Fin p, ∑ j : Fin p, ((if i = j then a else 0) + u*a) := by
        apply sum_le_sum
        intro i _
        rw [inner_sum]
        exact sum_le_sum (fun j _ => bound i j)
      _ = _ := by simp [Finset.sum_add_distrib,mul_add]
  have upper := abs_real_inner_le_norm (∑ i, A i) H
  simp [sum_inner,proj,hn] at upper
  have rel : (p : ℝ)*a ≤ ‖∑ i,A i‖ := by simpa only [abs_of_nonneg an] using upper
  have sqle := (pow_le_pow_left₀ (mul_nonneg pn.le an) rel 2).trans aa
  rcases an.eq_or_lt with e | pos
  · rw [← e]; positivity
  apply le_of_mul_le_mul_left _ (show 0 < (p : ℝ)^2 * a by positivity)
  calc
    _ = ((p : ℝ)*a)^2 := by ring
    _ ≤ _ := sqle
    _ = _ := by field_simp

end PC5219.Sparse
#print axioms PC5219.Sparse.iterate
#print axioms PC5219.Sparse.packing
