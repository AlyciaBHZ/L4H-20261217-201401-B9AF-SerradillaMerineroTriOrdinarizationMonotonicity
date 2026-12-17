import Mathlib



/-- The complement of the additive submonoid in the nonnegative integers. -/
def serradillaGaps (S : AddSubmonoid ℕ) : Set ℕ :=
  {n | n ∉ S}

/-- Section 6 counts the positive members through genus minus two, inclusive. -/
def serradillaDepthSet (S : AddSubmonoid ℕ) (g : ℕ) : Set ℕ :=
  {n | 0 < n ∧ n ≤ g - 2 ∧ n ∈ S}

/-- Eligibility for the serradillaCount in Section 6. -/
def serradillaEligible (g r : ℕ) (S : AddSubmonoid ℕ) : Prop :=
  ((serradillaGaps S).Finite ∧ (serradillaGaps S).ncard = g) ∧ (serradillaDepthSet S g).ncard = r ∧
    ∃ m F1 F2 F3 : ℕ,
      IsLeast {n : ℕ | 0 < n ∧ n ∈ S} m ∧ m ≤ g - 2 ∧
      (F3 < F2 ∧ F2 < F1 ∧ F1 ∉ S ∧ F2 ∉ S ∧ F3 ∉ S ∧
        ∀ n : ℕ, F3 < n → n ∉ S → n = F1 ∨ n = F2) ∧
      (let T := insert F3 ((S : Set ℕ) \ {m})
       ∀ a b : ℕ, a ∈ T → b ∈ T → a + b ∈ T)

/-- The number of serradillaEligible semigroups of genus g and depth r. -/
noncomputable def serradillaCount (g r : ℕ) : ℕ :=
  Set.ncard {S : AddSubmonoid ℕ | serradillaEligible g r S}


/-- Question 8.1, first clause, in arXiv:2612.26281v1. -/
def wishpool_target_prop : Prop :=
  ∀ g r : ℕ, 3 ≤ g → 0 < r →
    serradillaCount g r ≤ serradillaCount (g + 1) r
