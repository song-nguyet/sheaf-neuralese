import NeuraleseVerify.Basic

/-!
# Sheaf-Neuralese — cellular sheaf cohomology, Hodge orthogonality, holonomy

We formalise the scalar cellular sheaf on a filled triangle (3 vertices,
3 edges, one 2-simplex), checked in `crates/sheaf-core/src/sheaf_hodge.rs`:
* the cochain-complex identity `δ₁ ∘ δ₀ = 0`;
* global sections `H⁰ = ker δ₀` are exactly the constant 0-cochains;
* exact and coexact 1-cochains are orthogonal (`im δ₀ ⊥ im δ₁ᵀ`), the
  algebraic core of discrete Hodge decomposition;
* a frustrated `SO(2)` holonomy (90° rotation) has trivial fixed space, so it
  kills every global section.
-/

namespace Neuralese.Sheaf

structure V3 where
  x0 : Rat
  x1 : Rat
  x2 : Rat
  deriving DecidableEq, Repr

structure E3 where
  y01 : Rat
  y12 : Rat
  y02 : Rat
  deriving DecidableEq, Repr

/-- Coboundary `δ₀ : C⁰ → C¹`. -/
def d0 (x : V3) : E3 := ⟨x.x1 - x.x0, x.x2 - x.x1, x.x2 - x.x0⟩

/-- Coboundary `δ₁ : C¹ → C²` on the unique 2-simplex `[0,1,2]`. -/
def d1 (y : E3) : Rat := y.y01 + y.y12 - y.y02

/-- Edge inner product on 1-cochains. -/
def dotE (y z : E3) : Rat := y.y01*z.y01 + y.y12*z.y12 + y.y02*z.y02

/-- Adjunction `δ₁ᵀ : C² → C¹` (coexact 1-cochains). -/
def coexact (phi : Rat) : E3 := ⟨phi, phi, -phi⟩

theorem cochain_complex (x : V3) : d1 (d0 x) = 0 := by
  cases x; simp [d1, d0]; grind

/-- `H⁰ = ker δ₀` consists exactly of constant 0-cochains on the connected triangle. -/
theorem h0_iff_constant (x : V3) :
    d0 x = ⟨0, 0, 0⟩ ↔ (x.x0 = x.x1 ∧ x.x1 = x.x2) := by
  cases x
  constructor
  · intro h
    simp [d0] at h
    constructor <;> grind
  · intro h
    obtain ⟨h01, h12⟩ := h
    cases h01; cases h12
    simp [d0]; grind

theorem exact_coexact_orthogonal (x : V3) (phi : Rat) :
    dotE (d0 x) (coexact phi) = 0 := by
  cases x
  simp [dotE, d0, coexact]
  grind

/-- Equivalently `⟨δ₀x, δ₁ᵀφ⟩ = φ · δ₁(δ₀x) = 0`. -/
theorem exact_coexact_factor (x : V3) (phi : Rat) :
    dotE (d0 x) (coexact phi) = phi * d1 (d0 x) := by
  cases x; simp [dotE, d0, coexact, d1]; grind

/-- `SO(2)` quarter-turn holonomy (the frustrated loop of sheaf-neuralese). -/
def quarterTurn (v : Rat × Rat) : Rat × Rat := (-v.2, v.1)

theorem frustrated_holonomy_kills_H0 (v : Rat × Rat)
    (h : quarterTurn v = v) : v = (0, 0) := by
  obtain ⟨a, b⟩ := v
  simp [quarterTurn] at h
  obtain ⟨ha, hb⟩ := h
  apply Prod.ext <;> grind

/-- Two quarter turns equal the Möbius reflection `-I`; four equal the identity,
so the twisted loop has no flat nonzero section. -/
theorem quarterTurn_iters :
    quarterTurn (quarterTurn (1, 0)) = (-1, 0) ∧
    quarterTurn (quarterTurn (quarterTurn (quarterTurn (1, 0)))) = (1, 0) := by
  decide +kernel

/-- Exact/coexact orthogonality implies Pythagoras for a Hodge split
`y = yExact + yCoexact + yHarmonic` whenever the three summands are pairwise
orthogonal. -/
theorem hodge_energy_split (y e c h : E3)
    (hsum : y.y01 = e.y01 + c.y01 + h.y01)
    (hsum2 : y.y12 = e.y12 + c.y12 + h.y12)
    (hsum3 : y.y02 = e.y02 + c.y02 + h.y02)
    (hec : dotE e c = 0) (heh : dotE e h = 0) (hch : dotE c h = 0) :
    dotE y y = dotE e e + dotE c c + dotE h h := by
  cases y; cases e; cases c; cases h
  simp [dotE] at *
  grind

end Neuralese.Sheaf

namespace Neuralese.Sheaf

/-- Explicit discrete Hodge decomposition of a scalar triangle 1-cochain:
`y = exact (im δ₀) + coexact (im δ₁ᵀ)` with no harmonic part because the
triangle has `H¹ = 0`. -/
def hodgePhi (y : E3) : Rat := d1 y / 3

def hodgeCoexact (y : E3) : E3 := coexact (hodgePhi y)

def hodgeExact (y : E3) : E3 :=
  ⟨y.y01 - (hodgeCoexact y).y01,
   y.y12 - (hodgeCoexact y).y12,
   y.y02 - (hodgeCoexact y).y02⟩

def hodgePotential (y : E3) : V3 :=
  ⟨0, (hodgeExact y).y01, (hodgeExact y).y01 + (hodgeExact y).y12⟩

theorem hodge_cochain_identity (y : E3) : d1 (hodgeExact y) = 0 := by
  cases y
  simp [hodgeExact, hodgeCoexact, hodgePhi, d1, coexact]
  grind

theorem hodgeExact_is_exact (y : E3) : d0 (hodgePotential y) = hodgeExact y := by
  have h := hodge_cochain_identity y
  cases y
  simp [d0, hodgePotential, hodgeExact, hodgeCoexact, hodgePhi, d1, coexact] at h ⊢
  grind

theorem hodge_sum (y : E3) :
    y.y01 = (hodgeExact y).y01 + (hodgeCoexact y).y01 ∧
    y.y12 = (hodgeExact y).y12 + (hodgeCoexact y).y12 ∧
    y.y02 = (hodgeExact y).y02 + (hodgeCoexact y).y02 := by
  simp [hodgeExact]; grind

theorem hodge_orthogonal (y : E3) :
    dotE (hodgeExact y) (hodgeCoexact y) = 0 := by
  rw [← hodgeExact_is_exact y]
  exact exact_coexact_orthogonal (hodgePotential y) (hodgePhi y)

theorem hodge_energy_decomposition (y : E3) :
    dotE y y = dotE (hodgeExact y) (hodgeExact y) +
      dotE (hodgeCoexact y) (hodgeCoexact y) := by
  cases y
  simp [dotE, hodgeExact, hodgeCoexact, hodgePhi, coexact, d1]
  grind

/-- Linearity of `δ₀` on 0-cochains. -/
theorem d0_add (x y : V3) :
    d0 ⟨x.x0 + y.x0, x.x1 + y.x1, x.x2 + y.x2⟩ =
      ⟨(d0 x).y01 + (d0 y).y01,
       (d0 x).y12 + (d0 y).y12,
       (d0 x).y02 + (d0 y).y02⟩ := by
  cases x; cases y; simp [d0]; grind

/-- Linearity of `δ₁` on 1-cochains. -/
theorem d1_add (y z : E3) :
    d1 ⟨y.y01 + z.y01, y.y12 + z.y12, y.y02 + z.y02⟩ = d1 y + d1 z := by
  cases y; cases z; simp [d1]; grind

/-- Symmetry of the edge inner product. -/
theorem dotE_symm (y z : E3) : dotE y z = dotE z y := by
  cases y; cases z; simp [dotE]; grind

/-- Additivity of the edge inner product in its first argument. -/
theorem dotE_add_left (y z w : E3) :
    dotE ⟨y.y01 + z.y01, y.y12 + z.y12, y.y02 + z.y02⟩ w =
      dotE y w + dotE z w := by
  cases y; cases z; cases w; simp [dotE]; grind

/-- The edge inner product is positive semidefinite. -/
theorem dotE_nonneg (y : E3) : 0 ≤ dotE y y := by
  cases y with
  | mk a b c =>
    simp [dotE]
    have h0 := Neuralese.rat_mul_self_nonneg a
    have h1 := Neuralese.rat_mul_self_nonneg b
    have h2 := Neuralese.rat_mul_self_nonneg c
    exact Rat.add_nonneg (Rat.add_nonneg h0 h1) h2

/-- Adjunction for the coexact embedding: `⟨y, δ₁ᵀφ⟩ = φ · δ₁(y)`. -/
theorem coexact_adjoint (y : E3) (phi : Rat) :
    dotE y (coexact phi) = phi * d1 y := by
  cases y; simp [dotE, coexact, d1]; grind

theorem d1_coexact (phi : Rat) : d1 (coexact phi) = 3 * phi := by
  simp [d1, coexact]; grind

theorem coexact_dot (phi psi : Rat) :
    dotE (coexact phi) (coexact psi) = 3 * phi * psi := by
  simp [dotE, coexact]; grind

theorem coexact_injective (phi psi : Rat) (h : coexact phi = coexact psi) :
    phi = psi := by
  have h01 := congrArg E3.y01 h
  simp [coexact] at h01
  exact h01

end Neuralese.Sheaf
