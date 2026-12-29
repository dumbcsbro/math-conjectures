/-!
Self-contained Lean 4 disproof of the Pointwise Weak & Strong Multi-Target
Graph Pebbling Conjectures for D = e_0 + e_1 + e_2.

Zero external dependencies (pure Lean 4 core, no Mathlib, no sorry).
Minimal counterexample: n = 15, |E| = 21, sum(C) = 12 (CERT-N15-WEAK).
-/

namespace MultiTargetPebbling

/-! ## 1. Core Definitions: Graphs, Flows, LP Relaxation, and Sequential Pebbling -/

structure SimpleGraph (n : Nat) where
  adj : Fin n → Fin n → Bool
  symm : ∀ u v, adj u v = adj v u
  loopless : ∀ v, adj v v = false

def sumUpTo {n : Nat} : (k : Nat) → k ≤ n → (Fin n → Nat) → Nat
  | 0, _, _ => 0
  | k + 1, hk, f => sumUpTo k (Nat.le_of_succ_le hk) f + f ⟨k, hk⟩

def sumFin {n : Nat} (f : Fin n → Nat) : Nat :=
  sumUpTo n (Nat.le_refl n) f

def inFlow {n : Nat} (m : Fin n → Fin n → Nat) (v : Fin n) : Nat :=
  sumFin (fun u => m u v)

def outFlow {n : Nat} (m : Fin n → Fin n → Nat) (v : Fin n) : Nat :=
  sumFin (fun w => m v w)

/-- Static integer pebbling flow solving partial_2 m >= D - C. -/
def IsIntFlow {n : Nat} (G : SimpleGraph n) (C D : Fin n → Nat)
    (m : Fin n → Fin n → Nat) : Prop :=
  (∀ u v, G.adj u v = false → m u v = 0) ∧
  (∀ v, C v + inFlow m v ≥ D v + 2 * outFlow m v)

def IPFeasible {n : Nat} (G : SimpleGraph n) (C D : Fin n → Nat) : Prop :=
  ∃ m, IsIntFlow G C D m

/-- Exact rational LP relaxation: exists q > 0 and M = q * m in N^{2E} solving partial_2 m >= D - C. -/
def IsScaledFlow {n : Nat} (G : SimpleGraph n) (C D : Fin n → Nat)
    (q : Nat) (M : Fin n → Fin n → Nat) : Prop :=
  q > 0 ∧
  (∀ u v, G.adj u v = false → M u v = 0) ∧
  (∀ v, q * C v + inFlow M v ≥ q * D v + 2 * outFlow M v)

def LPFeasible {n : Nat} (G : SimpleGraph n) (C D : Fin n → Nat) : Prop :=
  ∃ q M, IsScaledFlow G C D q M

/-- Step-by-step execution of a sequential pebbling move list. -/
def execMoves {n : Nat} (adj : Fin n → Fin n → Bool) :
    List (Fin n × Fin n) → (Fin n → Nat) → Option (Fin n → Nat)
  | [], C => some C
  | (u, v) :: rest, C =>
    if adj u v && decide (C u ≥ 2) then
      execMoves adj rest
        (fun x => if x = u then C u - 2 else if x = v then C v + 1 else C x)
    else
      none

def SeqPebble {n : Nat} (G : SimpleGraph n) (C D : Fin n → Nat) : Prop :=
  ∃ moves Cfinal, execMoves G.adj moves C = some Cfinal ∧ ∀ v, Cfinal v ≥ D v

def unitDemand {n : Nat} (t0 t1 t2 : Fin n) (v : Fin n) : Nat :=
  (if v = t0 then 1 else 0) + (if v = t1 then 1 else 0) + (if v = t2 then 1 else 0)

def singleDemand {n : Nat} (r : Fin n) (k : Nat) (v : Fin n) : Nat :=
  if v = r then k else 0

/-- Assisted configuration C_r = C + sum_{o in T \ {r}} e_o. -/
def assist {n : Nat} (C : Fin n → Nat) (t0 t1 t2 r : Fin n) (v : Fin n) : Nat :=
  C v + (if (v = t0 ∨ v = t1 ∨ v = t2) ∧ v ≠ r then 1 else 0)

/-! ## 2. Exact Conjecture Statements -/

/-- Pointwise Weak Conjecture for D = e_0 + e_1 + e_2:
    LP_D feasible and all three assisted lifts C_r -> 3 e_r integrally feasible
    implies IP_D feasible. -/
def PointwiseWeakConjecture : Prop :=
  ∀ (n : Nat) (G : SimpleGraph n) (C : Fin n → Nat) (t0 t1 t2 : Fin n),
    t0 ≠ t1 → t1 ≠ t2 → t0 ≠ t2 →
    LPFeasible G C (unitDemand t0 t1 t2) →
    IPFeasible G (assist C t0 t1 t2 t0) (singleDemand t0 3) →
    IPFeasible G (assist C t0 t1 t2 t1) (singleDemand t1 3) →
    IPFeasible G (assist C t0 t1 t2 t2) (singleDemand t2 3) →
    IPFeasible G C (unitDemand t0 t1 t2)

/-- Pointwise Strong (Unassisted Sequential) Conjecture for D = e_0 + e_1 + e_2:
    All three unassisted sequential lifts C -> 3 e_r feasible implies
    C sequentially pebbles D = e_0 + e_1 + e_2. -/
def PointwiseStrongUnassistedConjecture : Prop :=
  ∀ (n : Nat) (G : SimpleGraph n) (C : Fin n → Nat) (t0 t1 t2 : Fin n),
    t0 ≠ t1 → t1 ≠ t2 → t0 ≠ t2 →
    SeqPebble G C (singleDemand t0 3) →
    SeqPebble G C (singleDemand t1 3) →
    SeqPebble G C (singleDemand t2 3) →
    SeqPebble G C (unitDemand t0 t1 t2)

/-! ## 3. General Summation and Flow Bridge Lemmas -/

private theorem sumUpTo_congr {n : Nat} (k : Nat) (hk : k ≤ n) (f g : Fin n → Nat)
    (h : ∀ i, f i = g i) : sumUpTo k hk f = sumUpTo k hk g := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [sumUpTo]
    rw [ih (Nat.le_of_succ_le hk), h ⟨k, hk⟩]

private theorem sumFin_congr {n : Nat} (f g : Fin n → Nat) (h : ∀ i, f i = g i) :
    sumFin f = sumFin g :=
  sumUpTo_congr n (Nat.le_refl n) f g h

private theorem sumUpTo_add {n : Nat} (k : Nat) (hk : k ≤ n) (f g : Fin n → Nat) :
    sumUpTo k hk (fun i => f i + g i) = sumUpTo k hk f + sumUpTo k hk g := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [sumUpTo]
    rw [ih (Nat.le_of_succ_le hk)]
    omega

private theorem sumUpTo_zero {n : Nat} (k : Nat) (hk : k ≤ n) (f : Fin n → Nat)
    (h : ∀ i : Fin n, i.val < k → f i = 0) : sumUpTo k hk f = 0 := by
  induction k with
  | zero => rfl
  | succ k ih =>
    simp only [sumUpTo]
    have h1 : sumUpTo k (Nat.le_of_succ_le hk) f = 0 :=
      ih (Nat.le_of_succ_le hk) (fun i hi => h i (Nat.lt_succ_of_lt hi))
    have h2 : f ⟨k, hk⟩ = 0 := h ⟨k, hk⟩ (Nat.lt_succ_self k)
    omega

private theorem sumUpTo_ite_eq {n : Nat} (k : Nat) (hk : k ≤ n) (a : Fin n) (c : Nat) :
    sumUpTo k hk (fun i => if i = a then c else 0) = if a.val < k then c else 0 := by
  induction k with
  | zero => simp [sumUpTo]
  | succ k ih =>
    simp only [sumUpTo]
    rw [ih (Nat.le_of_succ_le hk)]
    by_cases h : (⟨k, hk⟩ : Fin n) = a
    · have hval : a.val = k := (congrArg Fin.val h).symm
      have h1 : ¬ (a.val < k) := by omega
      have h2 : a.val < k + 1 := by omega
      simp [h, h1, h2]
    · have hne : k ≠ a.val := fun heq => h (Fin.ext heq)
      have hiff : a.val < k + 1 ↔ a.val < k := by omega
      simp [h, hiff]

private theorem inFlow_cond {n : Nat} {G : SimpleGraph n} {m : Fin n → Fin n → Nat}
    (hsupp : ∀ u v, G.adj u v = false → m u v = 0) (v : Fin n) :
    inFlow m v = sumFin (fun u => cond (G.adj u v) (m u v) 0) := by
  apply sumFin_congr
  intro u
  cases h : G.adj u v
  · exact hsupp u v h
  · rfl

private theorem outFlow_cond {n : Nat} {G : SimpleGraph n} {m : Fin n → Fin n → Nat}
    (hsupp : ∀ u v, G.adj u v = false → m u v = 0) (v : Fin n) :
    outFlow m v = sumFin (fun w => cond (G.adj v w) (m v w) 0) := by
  apply sumFin_congr
  intro w
  cases h : G.adj v w
  · exact hsupp v w h
  · rfl

theorem intFlow_mono {n : Nat} {G : SimpleGraph n} {C1 C2 D : Fin n → Nat}
    (hle : ∀ v, C1 v ≤ C2 v) (h : IPFeasible G C1 D) : IPFeasible G C2 D := by
  rcases h with ⟨m, hsupp, hbal⟩
  refine ⟨m, hsupp, fun v => ?_⟩
  have h1 := hle v
  have h2 := hbal v
  omega

theorem execMoves_implies_ipFeasible {n : Nat} (G : SimpleGraph n)
    (moves : List (Fin n × Fin n)) :
    ∀ C Cfinal, execMoves G.adj moves C = some Cfinal → IPFeasible G C Cfinal := by
  induction moves with
  | nil =>
    intro C Cfinal h
    simp only [execMoves] at h
    injection h with hEq
    subst hEq
    refine ⟨fun _ _ => 0, fun _ _ _ => rfl, fun v => ?_⟩
    have hin : inFlow (fun _ _ : Fin n => 0) v = 0 :=
      sumUpTo_zero n (Nat.le_refl n) _ (fun _ _ => rfl)
    have hout : outFlow (fun _ _ : Fin n => 0) v = 0 :=
      sumUpTo_zero n (Nat.le_refl n) _ (fun _ _ => rfl)
    omega
  | cons mv rest ih =>
    rcases mv with ⟨u, v⟩
    intro C Cfinal h
    simp only [execMoves] at h
    split at h
    · rename_i hcond
      have hpair := (Bool.and_eq_true _ _).mp hcond
      have hadj : G.adj u v = true := hpair.1
      have hge : C u ≥ 2 := of_decide_eq_true hpair.2
      have hne : u ≠ v := by
        intro heq
        subst heq
        rw [G.loopless] at hadj
        cases hadj
      let Cnext : Fin n → Nat :=
        fun x => if x = u then C u - 2 else if x = v then C v + 1 else C x
      rcases ih Cnext Cfinal h with ⟨m, hsupp, hbal⟩
      let mnext : Fin n → Fin n → Nat :=
        fun a b => (if a = u ∧ b = v then 1 else 0) + m a b
      refine ⟨mnext, ?_, ?_⟩
      · intro a b hab
        have hnot : ¬ (a = u ∧ b = v) := by
          rintro ⟨rfl, rfl⟩
          rw [hadj] at hab
          cases hab
        simp [mnext, hnot, hsupp a b hab]
      · intro x
        have hin : inFlow mnext x = (if x = v then 1 else 0) + inFlow m x := by
          unfold inFlow sumFin
          rw [sumUpTo_add]
          congr 1
          by_cases hxv : x = v
          · have hEq : (fun a => if a = u ∧ x = v then 1 else 0) =
                       (fun a => if a = u then 1 else 0) := by
              funext a; simp [hxv]
            rw [hEq, sumUpTo_ite_eq]
            simp [hxv, u.isLt]
          · have hEq : (fun a => if a = u ∧ x = v then 1 else 0) =
                       (fun _ => 0) := by
              funext a; simp [hxv]
            rw [hEq, sumUpTo_zero n (Nat.le_refl n) _ (fun _ _ => rfl)]
            simp [hxv]
        have hout : outFlow mnext x = (if x = u then 1 else 0) + outFlow m x := by
          unfold outFlow sumFin
          rw [sumUpTo_add]
          congr 1
          by_cases hxu : x = u
          · have hEq : (fun b => if x = u ∧ b = v then 1 else 0) =
                       (fun b => if b = v then 1 else 0) := by
              funext b; simp [hxu]
            rw [hEq, sumUpTo_ite_eq]
            simp [hxu, v.isLt]
          · have hEq : (fun b => if x = u ∧ b = v then 1 else 0) =
                       (fun _ => 0) := by
              funext b; simp [hxu]
            rw [hEq, sumUpTo_zero n (Nat.le_refl n) _ (fun _ _ => rfl)]
            simp [hxu]
        have hbx := hbal x
        rw [hin, hout]
        dsimp only [Cnext] at hbx
        by_cases hxu : x = u
        · subst hxu
          simp only [hne, ite_true, ite_false] at hbx ⊢
          omega
        · by_cases hxv : x = v
          · subst hxv
            simp only [hne.symm, ite_true, ite_false] at hbx ⊢
            omega
          · simp only [hxu, hxv, ite_false] at hbx ⊢
            omega
    · cases h

theorem seqPebble_implies_ipFeasible {n : Nat} {G : SimpleGraph n} {C D : Fin n → Nat}
    (h : SeqPebble G C D) : IPFeasible G C D := by
  rcases h with ⟨moves, Cfinal, hexec, hdom⟩
  rcases execMoves_implies_ipFeasible G moves C Cfinal hexec with ⟨m, hsupp, hbal⟩
  refine ⟨m, hsupp, fun v => ?_⟩
  have h1 := hbal v
  have h2 := hdom v
  omega

def checkMoves {n : Nat} (G : SimpleGraph n) (C D : Fin n → Nat)
    (moves : List (Fin n × Fin n)) : Bool :=
  match execMoves G.adj moves C with
  | none => false
  | some Cfinal => decide (∀ v : Fin n, Cfinal v ≥ D v)

theorem seqPebble_of_checkMoves {n : Nat} (G : SimpleGraph n) (C D : Fin n → Nat)
    (moves : List (Fin n × Fin n)) (h : checkMoves G C D moves = true) :
    SeqPebble G C D := by
  unfold checkMoves at h
  cases hx : execMoves G.adj moves C with
  | none => rw [hx] at h; cases h
  | some Cfinal =>
    rw [hx] at h
    exact ⟨moves, Cfinal, hx, of_decide_eq_true h⟩

/-! ## 4. The Minimal Counterexample (n = 15, |E| = 21, sum C = 12) -/

/--
Vertices of G15:
  0, 1, 2       : targets t0, t1, t2 (C = 0)
  3, 4, 5       : hubs a1, a2, a3 adjacent to {0, 2}, encoding M0 (C = 0)
  6, 7, 8       : hubs b1, b2, b3 adjacent to {1},    encoding M1 (C = 0)
  9..14         : cells u1..u6 (C = 2)
  M0 = {{9,10}, {11,12}, {13,14}}, M1 = {{9,11}, {10,13}, {12,14}}.
-/
def adj15Aux (u v : Nat) : Bool :=
  match u, v with
  | 0, 3 | 0, 4 | 0, 5 => true
  | 2, 3 | 2, 4 | 2, 5 => true
  | 1, 6 | 1, 7 | 1, 8 => true
  | 3, 9 | 3, 10 | 4, 11 | 4, 12 | 5, 13 | 5, 14 => true
  | 6, 9 | 6, 11 | 7, 10 | 7, 13 | 8, 12 | 8, 14 => true
  | _, _ => false

def adj15 (u v : Fin 15) : Bool :=
  adj15Aux u.val v.val || adj15Aux v.val u.val

def G15 : SimpleGraph 15 where
  adj := adj15
  symm := by decide
  loopless := by decide

def C15 (v : Fin 15) : Nat :=
  match v.val with
  | 9 | 10 | 11 | 12 | 13 | 14 => 2
  | _ => 0

/-! ### 4A. Unassisted Sequential Lifts 3e_0, 3e_1, 3e_2 (and Assisted Lifts) -/

def moves0 : List (Fin 15 × Fin 15) :=
  [(9, 3), (10, 3), (3, 0), (11, 4), (12, 4), (4, 0), (13, 5), (14, 5), (5, 0)]

def moves1 : List (Fin 15 × Fin 15) :=
  [(9, 6), (11, 6), (6, 1), (10, 7), (13, 7), (7, 1), (12, 8), (14, 8), (8, 1)]

def moves2 : List (Fin 15 × Fin 15) :=
  [(9, 3), (10, 3), (3, 2), (11, 4), (12, 4), (4, 2), (13, 5), (14, 5), (5, 2)]

theorem lift0_seq_G15 : SeqPebble G15 C15 (singleDemand 0 3) :=
  seqPebble_of_checkMoves G15 C15 (singleDemand 0 3) moves0 (by decide)

theorem lift1_seq_G15 : SeqPebble G15 C15 (singleDemand 1 3) :=
  seqPebble_of_checkMoves G15 C15 (singleDemand 1 3) moves1 (by decide)

theorem lift2_seq_G15 : SeqPebble G15 C15 (singleDemand 2 3) :=
  seqPebble_of_checkMoves G15 C15 (singleDemand 2 3) moves2 (by decide)

theorem lift0_assisted_G15 :
    IPFeasible G15 (assist C15 0 1 2 0) (singleDemand 0 3) :=
  intFlow_mono (fun _ => Nat.le_add_right _ _) (seqPebble_implies_ipFeasible lift0_seq_G15)

theorem lift1_assisted_G15 :
    IPFeasible G15 (assist C15 0 1 2 1) (singleDemand 1 3) :=
  intFlow_mono (fun _ => Nat.le_add_right _ _) (seqPebble_implies_ipFeasible lift1_seq_G15)

theorem lift2_assisted_G15 :
    IPFeasible G15 (assist C15 0 1 2 2) (singleDemand 2 3) :=
  intFlow_mono (fun _ => Nat.le_add_right _ _) (seqPebble_implies_ipFeasible lift2_seq_G15)

/-! ### 4B. Exact Rational LP_D Witness (q = 3, M = m0 + m1 + m2) -/

def flowLift0 (u v : Fin 15) : Nat :=
  match u.val, v.val with
  | 9, 3 | 10, 3 | 3, 0 | 11, 4 | 12, 4 | 4, 0 | 13, 5 | 14, 5 | 5, 0 => 1
  | _, _ => 0

def flowLift1 (u v : Fin 15) : Nat :=
  match u.val, v.val with
  | 9, 6 | 11, 6 | 6, 1 | 10, 7 | 13, 7 | 7, 1 | 12, 8 | 14, 8 | 8, 1 => 1
  | _, _ => 0

def flowLift2 (u v : Fin 15) : Nat :=
  match u.val, v.val with
  | 9, 3 | 10, 3 | 3, 2 | 11, 4 | 12, 4 | 4, 2 | 13, 5 | 14, 5 | 5, 2 => 1
  | _, _ => 0

def flowLP15 (u v : Fin 15) : Nat :=
  flowLift0 u v + flowLift1 u v + flowLift2 u v

theorem lpFeasible_G15 : LPFeasible G15 C15 (unitDemand 0 1 2) :=
  ⟨3, flowLP15, by decide, by decide, by decide⟩

/-! ### 4C. Exact Chvatal Rank-2 Proof of IP_D Infeasibility -/

private theorem tight_potential_zero {F_HT R_TH F_CH R_HC : Nat}
    (hT : F_HT ≥ 3 + 2 * R_TH)
    (hH : R_TH + F_CH ≥ 2 * F_HT + 2 * R_HC)
    (hU : 12 + R_HC ≥ 2 * F_CH) :
    R_TH = 0 ∧ R_HC = 0 := by
  omega

private theorem rank1_cut {a b x1 x2 y1 y2 : Nat}
    (ha : 2 * a ≤ x1 + x2) (hb : 2 * b ≤ y1 + y2)
    (hshared : x1 + y1 ≤ 1) (hx2 : x2 ≤ 1) (hy2 : y2 ≤ 1) :
    a + b ≤ 1 := by
  omega

private theorem rank2_zero {b a1 a2 a3 : Nat}
    (h1 : b + a1 ≤ 1) (h2 : b + a2 ≤ 1) (h3 : a3 ≤ 1) (hsum : a1 + a2 + a3 ≥ 2) :
    b = 0 := by
  omega

theorem not_ipFeasible_G15 : ¬ IPFeasible G15 C15 (unitDemand 0 1 2) := by
  rintro ⟨m, hsupp, hbal⟩
  -- Unfold the 15 exact vertex flow balance inequalities
  have h0 : m 3 0 + m 4 0 + m 5 0 ≥ 1 + 2 * (m 0 3 + m 0 4 + m 0 5) := by
    have hv := hbal 0
    rw [inFlow_cond hsupp 0, outFlow_cond hsupp 0] at hv
    change 0 + (0 + m 3 0 + m 4 0 + m 5 0) ≥ 1 + 2 * (0 + m 0 3 + m 0 4 + m 0 5) at hv
    omega
  have h1 : m 6 1 + m 7 1 + m 8 1 ≥ 1 + 2 * (m 1 6 + m 1 7 + m 1 8) := by
    have hv := hbal 1
    rw [inFlow_cond hsupp 1, outFlow_cond hsupp 1] at hv
    change 0 + (0 + m 6 1 + m 7 1 + m 8 1) ≥ 1 + 2 * (0 + m 1 6 + m 1 7 + m 1 8) at hv
    omega
  have h2 : m 3 2 + m 4 2 + m 5 2 ≥ 1 + 2 * (m 2 3 + m 2 4 + m 2 5) := by
    have hv := hbal 2
    rw [inFlow_cond hsupp 2, outFlow_cond hsupp 2] at hv
    change 0 + (0 + m 3 2 + m 4 2 + m 5 2) ≥ 1 + 2 * (0 + m 2 3 + m 2 4 + m 2 5) at hv
    omega
  have hT :
      (m 3 0 + m 4 0 + m 5 0) + (m 6 1 + m 7 1 + m 8 1) + (m 3 2 + m 4 2 + m 5 2) ≥
      3 + 2 * (m 0 3 + m 0 4 + m 0 5 + m 1 6 + m 1 7 + m 1 8 + m 2 3 + m 2 4 + m 2 5) := by
    omega

  have h3 : m 0 3 + m 2 3 + m 9 3 + m 10 3 ≥ 2 * (m 3 0 + m 3 2 + m 3 9 + m 3 10) := by
    have hv := hbal 3
    rw [inFlow_cond hsupp 3, outFlow_cond hsupp 3] at hv
    change 0 + (0 + m 0 3 + m 2 3 + m 9 3 + m 10 3) ≥
           0 + 2 * (0 + m 3 0 + m 3 2 + m 3 9 + m 3 10) at hv
    omega
  have h4 : m 0 4 + m 2 4 + m 11 4 + m 12 4 ≥ 2 * (m 4 0 + m 4 2 + m 4 11 + m 4 12) := by
    have hv := hbal 4
    rw [inFlow_cond hsupp 4, outFlow_cond hsupp 4] at hv
    change 0 + (0 + m 0 4 + m 2 4 + m 11 4 + m 12 4) ≥
           0 + 2 * (0 + m 4 0 + m 4 2 + m 4 11 + m 4 12) at hv
    omega
  have h5 : m 0 5 + m 2 5 + m 13 5 + m 14 5 ≥ 2 * (m 5 0 + m 5 2 + m 5 13 + m 5 14) := by
    have hv := hbal 5
    rw [inFlow_cond hsupp 5, outFlow_cond hsupp 5] at hv
    change 0 + (0 + m 0 5 + m 2 5 + m 13 5 + m 14 5) ≥
           0 + 2 * (0 + m 5 0 + m 5 2 + m 5 13 + m 5 14) at hv
    omega
  have h6 : m 1 6 + m 9 6 + m 11 6 ≥ 2 * (m 6 1 + m 6 9 + m 6 11) := by
    have hv := hbal 6
    rw [inFlow_cond hsupp 6, outFlow_cond hsupp 6] at hv
    change 0 + (0 + m 1 6 + m 9 6 + m 11 6) ≥
           0 + 2 * (0 + m 6 1 + m 6 9 + m 6 11) at hv
    omega
  have h7 : m 1 7 + m 10 7 + m 13 7 ≥ 2 * (m 7 1 + m 7 10 + m 7 13) := by
    have hv := hbal 7
    rw [inFlow_cond hsupp 7, outFlow_cond hsupp 7] at hv
    change 0 + (0 + m 1 7 + m 10 7 + m 13 7) ≥
           0 + 2 * (0 + m 7 1 + m 7 10 + m 7 13) at hv
    omega
  have h8 : m 1 8 + m 12 8 + m 14 8 ≥ 2 * (m 8 1 + m 8 12 + m 8 14) := by
    have hv := hbal 8
    rw [inFlow_cond hsupp 8, outFlow_cond hsupp 8] at hv
    change 0 + (0 + m 1 8 + m 12 8 + m 14 8) ≥
           0 + 2 * (0 + m 8 1 + m 8 12 + m 8 14) at hv
    omega
  have hH :
      (m 0 3 + m 0 4 + m 0 5 + m 1 6 + m 1 7 + m 1 8 + m 2 3 + m 2 4 + m 2 5) +
      (m 9 3 + m 10 3 + m 11 4 + m 12 4 + m 13 5 + m 14 5 +
       m 9 6 + m 11 6 + m 10 7 + m 13 7 + m 12 8 + m 14 8) ≥
      2 * ((m 3 0 + m 4 0 + m 5 0) + (m 6 1 + m 7 1 + m 8 1) + (m 3 2 + m 4 2 + m 5 2)) +
      2 * (m 3 9 + m 3 10 + m 4 11 + m 4 12 + m 5 13 + m 5 14 +
           m 6 9 + m 6 11 + m 7 10 + m 7 13 + m 8 12 + m 8 14) := by
    have h345 : (m 0 3 + m 0 4 + m 0 5 + m 2 3 + m 2 4 + m 2 5) +
        (m 9 3 + m 10 3 + m 11 4 + m 12 4 + m 13 5 + m 14 5) ≥
        2 * ((m 3 0 + m 4 0 + m 5 0) + (m 3 2 + m 4 2 + m 5 2)) +
        2 * (m 3 9 + m 3 10 + m 4 11 + m 4 12 + m 5 13 + m 5 14) := by
      clear h0 h1 h2 hT h6 h7 h8 hbal hsupp; omega
    have h678 : (m 1 6 + m 1 7 + m 1 8) +
        (m 9 6 + m 11 6 + m 10 7 + m 13 7 + m 12 8 + m 14 8) ≥
        2 * (m 6 1 + m 7 1 + m 8 1) +
        2 * (m 6 9 + m 6 11 + m 7 10 + m 7 13 + m 8 12 + m 8 14) := by
      clear h0 h1 h2 hT h3 h4 h5 h345 hbal hsupp; omega
    clear h0 h1 h2 hT h3 h4 h5 h6 h7 h8 hbal hsupp
    omega

  have h9 : 2 + m 3 9 + m 6 9 ≥ 2 * (m 9 3 + m 9 6) := by
    have hv := hbal 9
    rw [inFlow_cond hsupp 9, outFlow_cond hsupp 9] at hv
    change 2 + (0 + m 3 9 + m 6 9) ≥ 0 + 2 * (0 + m 9 3 + m 9 6) at hv
    omega
  have h10 : 2 + m 3 10 + m 7 10 ≥ 2 * (m 10 3 + m 10 7) := by
    have hv := hbal 10
    rw [inFlow_cond hsupp 10, outFlow_cond hsupp 10] at hv
    change 2 + (0 + m 3 10 + m 7 10) ≥ 0 + 2 * (0 + m 10 3 + m 10 7) at hv
    omega
  have h11 : 2 + m 4 11 + m 6 11 ≥ 2 * (m 11 4 + m 11 6) := by
    have hv := hbal 11
    rw [inFlow_cond hsupp 11, outFlow_cond hsupp 11] at hv
    change 2 + (0 + m 4 11 + m 6 11) ≥ 0 + 2 * (0 + m 11 4 + m 11 6) at hv
    omega
  have h12 : 2 + m 4 12 + m 8 12 ≥ 2 * (m 12 4 + m 12 8) := by
    have hv := hbal 12
    rw [inFlow_cond hsupp 12, outFlow_cond hsupp 12] at hv
    change 2 + (0 + m 4 12 + m 8 12) ≥ 0 + 2 * (0 + m 12 4 + m 12 8) at hv
    omega
  have h13 : 2 + m 5 13 + m 7 13 ≥ 2 * (m 13 5 + m 13 7) := by
    have hv := hbal 13
    rw [inFlow_cond hsupp 13, outFlow_cond hsupp 13] at hv
    change 2 + (0 + m 5 13 + m 7 13) ≥ 0 + 2 * (0 + m 13 5 + m 13 7) at hv
    omega
  have h14 : 2 + m 5 14 + m 8 14 ≥ 2 * (m 14 5 + m 14 8) := by
    have hv := hbal 14
    rw [inFlow_cond hsupp 14, outFlow_cond hsupp 14] at hv
    change 2 + (0 + m 5 14 + m 8 14) ≥ 0 + 2 * (0 + m 14 5 + m 14 8) at hv
    omega
  have hU :
      12 + (m 3 9 + m 3 10 + m 4 11 + m 4 12 + m 5 13 + m 5 14 +
            m 6 9 + m 6 11 + m 7 10 + m 7 13 + m 8 12 + m 8 14) ≥
      2 * (m 9 3 + m 10 3 + m 11 4 + m 12 4 + m 13 5 + m 14 5 +
           m 9 6 + m 11 6 + m 10 7 + m 13 7 + m 12 8 + m 14 8) := by
    clear h0 h1 h2 h3 h4 h5 h6 h7 h8 hT hH hbal hsupp
    omega

  -- Tight potential Phi_T(C) = Phi_T(D) = 3 forces all 21 reverse arcs to zero
  have ⟨hR_TH, hR_HC⟩ := tight_potential_zero hT hH hU

  -- Clean forward-only cell capacities
  have hc9  : m 9 3 + m 9 6 ≤ 1 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h10 h11 h12 h13 h14 hT hH hU hR_TH hbal hsupp; omega
  have hc10 : m 10 3 + m 10 7 ≤ 1 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h11 h12 h13 h14 hT hH hU hR_TH hbal hsupp; omega
  have hc11 : m 11 4 + m 11 6 ≤ 1 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h12 h13 h14 hT hH hU hR_TH hbal hsupp; omega
  have hc12 : m 12 4 + m 12 8 ≤ 1 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h13 h14 hT hH hU hR_TH hbal hsupp; omega
  have hc13 : m 13 5 + m 13 7 ≤ 1 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h14 hT hH hU hR_TH hbal hsupp; omega
  have hc14 : m 14 5 + m 14 8 ≤ 1 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 hT hH hU hR_TH hbal hsupp; omega

  -- Clean forward-only hub balance inequalities
  have ha1 : 2 * (m 3 0 + m 3 2) ≤ m 9 3 + m 10 3 := by clear h0 h1 h2 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_HC hc9 hc10 hc11 hc12 hc13 hc14 hbal hsupp; omega
  have ha2 : 2 * (m 4 0 + m 4 2) ≤ m 11 4 + m 12 4 := by clear h0 h1 h2 h3 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_HC hc9 hc10 hc11 hc12 hc13 hc14 ha1 hbal hsupp; omega
  have ha3 : 2 * (m 5 0 + m 5 2) ≤ m 13 5 + m 14 5 := by clear h0 h1 h2 h3 h4 h6 h7 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_HC hc9 hc10 hc11 hc12 hc13 hc14 ha1 ha2 hbal hsupp; omega
  have hb1 : 2 * m 6 1 ≤ m 9 6 + m 11 6 := by clear h0 h1 h2 h3 h4 h5 h7 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_HC hc9 hc10 hc11 hc12 hc13 hc14 ha1 ha2 ha3 hbal hsupp; omega
  have hb2 : 2 * m 7 1 ≤ m 10 7 + m 13 7 := by clear h0 h1 h2 h3 h4 h5 h6 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_HC hc9 hc10 hc11 hc12 hc13 hc14 ha1 ha2 ha3 hb1 hbal hsupp; omega
  have hb3 : 2 * m 8 1 ≤ m 12 8 + m 14 8 := by clear h0 h1 h2 h3 h4 h5 h6 h7 h9 h10 h11 h12 h13 h14 hT hH hU hR_HC hc9 hc10 hc11 hc12 hc13 hc14 ha1 ha2 ha3 hb1 hb2 hbal hsupp; omega

  have sum_a : (m 3 0 + m 3 2) + (m 4 0 + m 4 2) + (m 5 0 + m 5 2) ≥ 2 := by
    clear h1 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_TH hR_HC hc9 hc10 hc11 hc12 hc13 hc14 ha1 ha2 ha3 hb1 hb2 hb3 hbal hsupp
    omega
  have sum_b : m 6 1 + m 7 1 + m 8 1 ≥ 1 := by
    clear h0 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_TH hR_HC hc9 hc10 hc11 hc12 hc13 hc14 ha1 ha2 ha3 hb1 hb2 hb3 sum_a hbal hsupp
    omega

  clear h0 h1 h2 h3 h4 h5 h6 h7 h8 h9 h10 h11 h12 h13 h14 hT hH hU hR_TH hR_HC hbal hsupp

  -- Individual hub upper bounds
  have cap_a1 : m 3 0 + m 3 2 ≤ 1 := by omega
  have cap_a2 : m 4 0 + m 4 2 ≤ 1 := by omega
  have cap_a3 : m 5 0 + m 5 2 ≤ 1 := by omega

  -- Six Chvatal rank-1 cuts from shared cells between M0 and M1
  have cut_b1_a1 : m 6 1 + (m 3 0 + m 3 2) ≤ 1 :=
    rank1_cut hb1 ha1 (by omega) (by omega) (by omega)
  have cut_b1_a2 : m 6 1 + (m 4 0 + m 4 2) ≤ 1 :=
    rank1_cut (by omega : 2 * m 6 1 ≤ m 11 6 + m 9 6) ha2 (by omega) (by omega) (by omega)
  have cut_b2_a1 : m 7 1 + (m 3 0 + m 3 2) ≤ 1 :=
    rank1_cut hb2 (by omega : 2 * (m 3 0 + m 3 2) ≤ m 10 3 + m 9 3) (by omega) (by omega) (by omega)
  have cut_b2_a3 : m 7 1 + (m 5 0 + m 5 2) ≤ 1 :=
    rank1_cut (by omega : 2 * m 7 1 ≤ m 13 7 + m 10 7) ha3 (by omega) (by omega) (by omega)
  have cut_b3_a2 : m 8 1 + (m 4 0 + m 4 2) ≤ 1 :=
    rank1_cut hb3 (by omega : 2 * (m 4 0 + m 4 2) ≤ m 12 4 + m 11 4) (by omega) (by omega) (by omega)
  have cut_b3_a3 : m 8 1 + (m 5 0 + m 5 2) ≤ 1 :=
    rank1_cut (by omega : 2 * m 8 1 ≤ m 14 8 + m 12 8)
              (by omega : 2 * (m 5 0 + m 5 2) ≤ m 14 5 + m 13 5)
              (by omega) (by omega) (by omega)

  -- Chvatal rank-2 cuts force y_{b1} = y_{b2} = y_{b3} = 0, contradicting sum_b >= 1
  have z6 : m 6 1 = 0 := rank2_zero cut_b1_a1 cut_b1_a2 cap_a3 sum_a
  have z7 : m 7 1 = 0 := rank2_zero cut_b2_a1 cut_b2_a3 cap_a2 (by omega)
  have z8 : m 8 1 = 0 := rank2_zero cut_b3_a2 cut_b3_a3 cap_a1 (by omega)
  omega

/-! ## 5. Main Disproof Theorems -/

theorem disprove_pointwise_weak_conjecture : ¬ PointwiseWeakConjecture := by
  intro hconj
  have hip : IPFeasible G15 C15 (unitDemand 0 1 2) :=
    hconj 15 G15 C15 0 1 2
      (by decide) (by decide) (by decide)
      lpFeasible_G15
      lift0_assisted_G15
      lift1_assisted_G15
      lift2_assisted_G15
  exact not_ipFeasible_G15 hip

theorem disprove_pointwise_strong_unassisted_conjecture :
    ¬ PointwiseStrongUnassistedConjecture := by
  intro hconj
  have hseq : SeqPebble G15 C15 (unitDemand 0 1 2) :=
    hconj 15 G15 C15 0 1 2
      (by decide) (by decide) (by decide)
      lift0_seq_G15
      lift1_seq_G15
      lift2_seq_G15
  exact not_ipFeasible_G15 (seqPebble_implies_ipFeasible hseq)

#print axioms disprove_pointwise_weak_conjecture
#print axioms disprove_pointwise_strong_unassisted_conjecture

end MultiTargetPebbling
