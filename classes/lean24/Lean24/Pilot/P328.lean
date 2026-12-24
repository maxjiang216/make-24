import Mathlib

/-- Pilot: formulas 328 `((d-a)*c)+b` and 723 `(d*b)-(c*a)` both 24, a ≥ 1, b c d ≥ 601,
forces formula 623 `((a-d)*b)-c` = 24. Mirrors the gaps.py tree: gap a,d { a=d: dead ; a=d+t: t=1 covered, t≥2 dead ;
d=a+t: dead }. -/
theorem p328_723 (a b c d : ℤ) (ha : 1 ≤ a) (hb : 601 ≤ b) (hc : 601 ≤ c) (hd : 601 ≤ d)
    (h1 : -a*c + b + c*d - 24 = 0) (h2 : -a*c + b*d - 24 = 0) :
    a*b - b*d - c - 24 = 0 := by
  rcases lt_trichotomy a d with h | rfl | h
  · -- d = a + t, t ≥ 1
    obtain ⟨t, ht, rfl⟩ : ∃ t, 1 ≤ t ∧ d = a + t := ⟨d - a, by omega, by ring⟩
    nlinarith
  · nlinarith
  · obtain ⟨t, ht, rfl⟩ : ∃ t, 1 ≤ t ∧ a = d + t := ⟨a - d, by omega, by ring⟩
    rcases (show t = 1 ∨ 2 ≤ t by omega) with rfl | ht2
    · nlinarith
    · nlinarith
