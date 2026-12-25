# Mathematical Reference

Quick reference for the core ray, wave, spectral, lens, PBR and atmosphere
formulas in prakash.

⚠ **This file is a subset, not a complete index, and 2.2.8 narrowed the claim
rather than pretending otherwise.** It previously said "all physics formulas".
Not covered here: CIE 13.3 colour rendering (R_i = 100 - 4.6*dE_i in CIE 1964
W*U*V* after the von Kries c/d adaptation, with the reference illuminant chosen
Planckian below 5000 K and D-series above), the thin-film transfer matrix, the
Zernike/Strehl family, Malus/Jones/Mueller polarisation, the Conrady and
Herzberger dispersion models, fibre NA / V-number / mode-field diameter, and
Huygens-Fresnel propagation. For those, the source comments are the reference —
they carry the derivations and the measured validation tables.

## Ray Optics

### Snell's Law
n₁ sin θ₁ = n₂ sin θ₂

### Fresnel Equations
Rs = ((n₁ cos θᵢ - n₂ cos θₜ) / (n₁ cos θᵢ + n₂ cos θₜ))²
Rp = ((n₂ cos θᵢ - n₁ cos θₜ) / (n₂ cos θᵢ + n₁ cos θₜ))²

### Fresnel at Normal Incidence
R = ((n₁ - n₂) / (n₁ + n₂))²

### Brewster's Angle
θ_B = arctan(n₂ / n₁)

### Critical Angle
θ_c = arcsin(n₂ / n₁)

### Fresnel Amplitudes (complex)
Time dependence e^(-iωt), ñ = n + ik. With q = ñ cos θₜ = √(ñ² − (n₁ sin θᵢ)²), Im q ≥ 0,
and c = cos θᵢ:

r_s = (n₁c − q) / (n₁c + q)            t_s = 2n₁c / (n₁c + q)

r_p = (ñ²c − n₁q) / (ñ²c + n₁q)        t_p = 2n₁ñc / (ñ²c + n₁q)

Power: T_s = Re(q)/(n₁c) |t_s|², T_p = Re(q ñ*/ñ)/(n₁c) |t_p|². The sign is Chipman's, with
E_r = r_s ŝ + r_p p̂′ and p̂′ = k̂′ × ŝ, so r_p = −r_s at normal incidence and a perfect
conductor has r_s = −1, r_p = +1.

### Polarization Ray Tracing (Chipman)
For a ray k̂ at a surface of normal η̂, leaving along k̂′: ŝ = k̂ × η̂ / |k̂ × η̂|, p̂ = k̂ × ŝ,
p̂′ = k̂′ × ŝ, and in global coordinates E′ = P E with

P = a_s ŝŝᵀ + a_p p̂′p̂ᵀ + k̂′k̂ᵀ = O_out diag(a_s, a_p, 1) O_inᵀ

where (a_s, a_p) is (t_s, t_p) on refraction and (r_s, r_p) on reflection. A path multiplies:
P_total = P_N ⋯ P₂ P₁.

The geometry alone is Q = ŝŝᵀ ± p̂′p̂ᵀ + k̂′k̂ᵀ, + on refraction and − on reflection, where it is
the mirror matrix I − 2η̂η̂ᵀ. QᵀP on the plane transverse to the first k̂ is a 2×2 Jones matrix
J in the input frame. With singular values Λ₁ ≥ Λ₂:

Diattenuation D = (Λ₁² − Λ₂²) / (Λ₁² + Λ₂²)

Retardance δ = the phase between the eigenstates of U, J = U H, H = √(JᴴJ). A reflection reads
from an ideal mirror, so one total internal reflection gives π − δ_TIR and two give 2 δ_TIR,
with tan(δ_TIR/2) = cos θ √(sin²θ − n²) / sin²θ (Born & Wolf), n = n₂/n₁.

### Beer-Lambert
I = I₀ exp(-αd)

### Cauchy Dispersion
n(λ) = B + C/λ²

### Sellmeier Dispersion
n²(λ) = 1 + Σ Bᵢλ² / (λ² - Cᵢ)

`sellmeier_n_at` answers NaN for λ not finite and > 0, within 1e-15 µm² of a pole, and where
n² < 0 (inside an absorption band there is no real index); 0 < n < 1 comes back as computed.
Through 2.15.0 it clamped n² < 1 to 1, dropped a term at its pole, and read λ ≤ 0 as 1.0 or
n(|λ|). The Cauchy, Schott and Conrady forms share the wavelength domain.

### Abbe Number
V = (n_d - 1) / (n_F - n_C)

### Prism Deviation
δ = 2 arcsin(n sin(α/2)) - α

### Sellmeier Derivatives and Group Index (2.10.0)
With f = n² = 1 + Σ Bλ²/(λ² − C):
f′ = Σ −2BCλ/(λ² − C)², f″ = Σ 2BC(3λ² + C)/(λ² − C)³,
n′ = f′/(2n), n″ = (f″ − 2n′²)/(2n), N_g = n − λn′.
Analytic, not differenced. NaN at a pole (a term with B ≠ 0 inside the 1e-15 guard), as
`sellmeier_n_at` is. A B = 0 term is skipped, so diamond's placeholder (0, 1) is not a pole
at 1 µm.

## Fiber Chromatic Dispersion (`ray_fiber`, 2.10.0)

Units: wavelength and core radius in µm (the Sellmeier convention);
D in ps/(nm·km) = −λ n″ × 10¹²/299792458 with n″ in µm⁻².

### Material dispersion
D_m = −(λ/c) d²n/dλ². D > 0 is anomalous: the group delay grows with λ, so
short wavelengths travel faster. Fused silica (Malitson) crosses zero at
**1.2727539 µm**, BK7 at 1.3220 µm.

### LP01 mode (weak guidance)
U J₁(U)/J₀(U) = W K₁(W)/K₀(W), U² + W² = V², b = W²/V².
- g(U) = U J₁/J₀ is formed by the backward continued fraction t ← U²/(2k − t),
  k = 20…1.
- h(W) = W K₁/K₀ uses the ascending series for W < 1 and Steed's continued fraction z
  for W ≥ 1, where h = W + ½ − z/4.
- The root is solved by bracketed Newton: in U when U < W, and in s = ln W
  otherwise. Small V, where W ~ 2e^(¼−γ) e^(−2/V²) ≈ 1.44 e^(−2/V²), is therefore
  resolved down to W = e⁻⁸⁰⁰ (V ≈ 0.05).
- The upper bracket is the largest double BELOW j01. The domain is V ≤ 2⁴⁸; past
  ~1e16 a double cannot place the root beside J0's zero.
- Pinned values: b(1) = 0.0409504, b(2) = 0.4161634, b(2.4) = 0.5300264,
  b(2.405) = 0.5312608.

### Waveguide factor V d²(Vb)/dV²
Found by implicit differentiation of the eigenvalue equation, using
g′ = U + X²/U, g″ = 1 + 2Xg′/U − X²/U², h′ = (X² − W²)/W and
h″ = 2Xh′/W − X²/W² − 1, where X is the common value.

Each solve branch has its own cancellation-free form:
- **s-branch:** in s = ln W. Every term carries W² explicitly.
- **U-branch:** in U, with h − W = ½ − z/4 and 4(h − W) − 2 = −z read from the
  continued fraction.

Pinned values: 1.34557 at V = 1, 0.462258 at V = 2 and 0.195086 at V = 2.4. The factor
crosses zero just above V = 3.

### Waveguide and total dispersion
- **Gloge / Keiser:** D_w = −(n₂Δ/(cλ)) · V d²(Vb)/dV², with
  Δ = (n₁² − n₂²)/(2n₁²).
  - This is the textbook split's form. To first order in Δ, the model's own
    waveguide term carries N_g²/n₂ in place of n₂, which is Agrawal's form and
    2.6% larger for silica at 1.55 µm.
- **Total (`fiber_dispersion`):** the cladding is a Sellmeier material and the core
  is n₁ = n₂/√(1 − 2Δ) at constant Δ.
  - n_eff = n₂ √(1 + ρb) with ρ = 2Δ/(1 − 2Δ), and V = 2πa n₂ √ρ/λ.
  - D = −(λ/c) n_eff″, taken by the chain rule through b′ and b″.
  - D_m + D_w misses it by −0.048 ps/(nm·km) of 17.11 at SMF-like Δ = 0.36%,
    a = 4.1 µm, 1.55 µm. That splits into +0.085 from the cross term, −0.123 from
    the prefactor and −0.010 at second order.
  - ⚠ **Weak guidance.** b is the scalar LP01 mode. Against an exact vector (HE11)
    solution of the same model, the error grows as ~Δ²: −0.035 (0.2%) at
    Δ = 0.36%, and −0.49 (11%) at Δ = 1% with a = 2 µm.
  - Zero dispersion is found by Illinois false position. Three steps that fail to
    halve the bracket trigger a bisection, geometric while the ends are more than 4×
    apart.
  - The ends must have strictly opposite, nonzero D. D underflows to exactly 0
    past ~2e81 µm, so such an end is refused rather than returned.
  - At SMF-like parameters the zero is at 1.29680 µm.

## GRIN Ray Tracing (`ray_grin`, 2.8.0)

### The ray equation (Sharma, Kumar & Ghatak 1982)
d/ds(n dr/ds) = ∇n, rewritten with dt = ds/n and the optical direction T = n dr/ds:

d²R/dt² = D(R),  D = n∇n = ½∇(n²),  T = dR/dt,  |T| = n.

Integrated with their Runge-Kutta-Nyström scheme, fourth order, three D
evaluations per step (the end point's D is the next step's first):

A = Δt D(R),  B = Δt D(R + (Δt/2)T + (Δt/8)A),  C = Δt D(R + Δt T + (Δt/2)B)
R′ = R + Δt [T + (A + 2B)/6],  T′ = T + (A + 4B + C)/6

Optical path: OPL = ∫n ds = ∫n² dt, by the two-point Hermite rule
Δt/2 (f₀ + f₁) + Δt²/12 (f₀′ − f₁′) with f = n², f′ = 2 D·T. That is also fourth order and
costs nothing, because n² and D at both ends are already known.

**The step is an arc length, every step:** Δt = min(step/n(start), step/n(here)). The cap
stops Δt growing where n falls towards 0. The global error is O(step⁴), with measured
ratios of 16.3–16.9 per halving.

A step is re-taken at half the length, up to 40 times, when it does not behave like a
step of a ray:
- a stage point has no index;
- T turns by more than 0.5 rad;
- n² changes by more than 2×;
- the optical path does not grow.

A trace stops at once if |T| drifts 10% from n. It is refused if |T|²/n² is more than
2·10⁻³ from 1 at its end. That end check is **relative to the index at the end**:
drift made where n is large reads (n_max/n_end)² larger where the ray lands. So a trace
landing in much lower index than it crossed needs a proportionally smaller step, and
may be refused even when its result would have been accurate. Rescaling the check by
n_max instead let 0.29 rad direction errors through. A fish-eye trace is capped at an
optical path of 2πn₀R: every fish-eye ray is a closed circle of optical length πn₀R.
None of this is error control: it keeps a coarse step from returning garbage as success.

A trace ends exactly on its boundary (a plane z = z_end, or a sphere left from inside):
- the step before is clamped to 9/8 of the crossing that the step's own quadratic
  g + g′t + g″t²/2 predicts (curvature included, so a ray skimming a sphere's rim
  from inside is not slowed to a crawl);
- a crossing inside a step whose ends are both inside, such as a thin cap grazed on
  the way out, is found as a peak of the cubic Hermite interpolant of g, from g and
  dg/dt at the step ends;
- the crossing step is then re-taken with Δt = τ, and τ is found by safeguarded
  Newton on g(step(τ)) = 0.

The sphere's tolerances scale with R(R + |c|), the rounding of |X − c|² − R². A rod's
wall is a cylinder r = a, checked the same way: the largest r² within a step is the
peak of the Hermite cubic of r², with d(r²)/dt = 2(xT_x + yT_y).

### Profiles
| Profile | n | D = ½∇n² |
|---|---|---|
| SELFOC (NSG form) | n² = n₀²[1 − (gr)² + h₄(gr)⁴ + h₆(gr)⁶] | n₀²g²(−1 + 2h₄u + 3h₆u²)(x, y, 0), u = (gr)² |
| sech | n₀ sech(gr) | −n² g² (tanh(gr)/(gr)) (x, y, 0) |
| polynomial ("gradient 3") | n₀ + n_r2 r² + n_r4 r⁴ + n_r6 r⁶ + n_z1 z + n_z2 z² + n_z3 z³ | n∇n |
| Luneburg | n_s √(2 − ρ²/R²) | −n_s² (R − c)/R² |
| Maxwell fish-eye | n₀ / (1 + ρ²/R²) | −2n₀² (R − c) / (R² (1 + ρ²/R²)³) |

### Closed forms the tests pin
- **Parabolic-n² SELFOC** (h₄ = h₆ = 0): D is linear, so x and y are harmonic in t
  with ω = n₀g and T_z is constant. Every ray, meridional or skew, is exact.
  Pitch 2πβ/(n₀g) with β = T_z, and 2π/g paraxially.
- **sech:** meridional rays satisfy sinh(gy) = C sin(gz + φ). Every one is periodic
  with period 2π/g, so a collimated fan focuses exactly on axis at a quarter pitch.
  SELFOC with h₄ = 2/3, h₆ = −17/45 matches it through (gr)⁶.
- **Linear axial n = n₀ + az:** transverse T is conserved (Snell) and
  y(z) = (β/a)[acosh(n/β)]. OPL = [n√(n² − β²) + β² acosh(n/β)]/(2a) between the
  end indices.
- **Luneburg:** a harmonic oscillator with ω = n_s/R. A collimated beam, at any height
  and in any direction d, focuses at c + Rd and leaves along −P/R (P the entry point).
  OPL from the tangent plane is n_s R(1 + π/2) on every ray.
- **Maxwell fish-eye:** every ray from P meets again at −R²P/|P|² (relative to the
  centre), with OPL n₀πR/2. A point on ρ = R images to its antipode.

### SELFOC paraxial optics
Pitch 2π/g. A rod of length L between flat faces, index n_ext outside, on
(height, real slope):

[ cos gL, sin gL · n_ext/(n₀g) ; −sin gL · n₀g/n_ext, cos gL ]

So a quarter-pitch rod has A = D = 0 and focal length 1/(n₀g) in air.

## Wave Optics

### Interference
I = A₁² + A₂² + 2A₁A₂ cos(δ)

### Phase from Path Difference
δ = 2π Δ/λ

### Thin Film Reflectance
R = sin²(2πnt/λ), normalised: a film in a lower-index medium (a soap or oil film in air), two
equal beams, the one from the top face shifted by π (Hecht 9.4.1). 0 for a vanishing film, 1
at a quarter wave. Through 2.15.0 the π was added to the phase and then halved again with it,
which gave cos²(2πnt/λ), 1 − R.

### Linear Polarizer (Jones)
I(θ) = |eₓ cos θ + e_y e^{iφ} sin θ|² = eₓ² cos²θ + e_y² sin²θ + 2eₓe_y sin θ cos θ cos φ for the
state (eₓ, e_y e^{iφ}) behind a polarizer at θ from x; Malus's law when φ = 0. Through 2.15.0 the
phase was ignored, so circular light passed whole.

### Single-Slit Diffraction
I(θ) = I₀ (sin β / β)² where β = πa sin θ / λ

### Double-Slit Diffraction
I(θ) = 4 I₀ (sin β / β)² cos²(γ) where γ = πd sin θ / λ

(the two-slit term peaks at 4I₀, matching the implementation and the Rust original)

### Diffraction Grating
d sin θ = mλ

### Airy Pattern
I(θ) = I₀ [2J₁(x)/x]² where x = πD sin θ / λ

The first dark ring is at sin θ = (j₁,₁/π) λ/D = 1.2196698913 λ/D, j₁,₁ = 3.8317059702 (A&S
Table 9.5). 2.15.1 corrected the constant from 1.2196705.

### Rayleigh Criterion
θ_min = 1.22 λ/D

### Fabry-Perot Transmittance
T = 1 / (1 + F sin²(δ/2))

### Fabry-Perot Finesse
F = π√R / (1 - R)

The Fabry-Pérot functions answer NaN unless R is finite and in [0, 1): R = 1 has no finite
finesse, and outside [0, 1] there is no mirror (R = −0.5 gave T = 9).

### Fabry-Perot Free Spectral Range
FSR = c / (2nt)

### Coherence Length
L_c = λ² / Δλ

### Coherence Time
τ_c = λ² / (c Δλ)

### Fresnel Number
N_F = a² / (λz)

### Fresnel Integrals
C(x) = ∫₀ˣ cos(πt²/2) dt
S(x) = ∫₀ˣ sin(πt²/2) dt

Evaluated by Moshier's Cephes `fresnl` (2.15.1): rational fits in x⁴ below x² = 2.5625, and
above it the auxiliary functions f, g, rational in 1/(πx²)²,
C = ½ + (f sin(πx²/2) − g cos(πx²/2))/(πx), S = ½ − (f cos + g sin)/(πx).
The phase is reduced in cycles, x²/4, from x² split exactly (Dekker), so it keeps its digits
at large x. Against a 120-digit reference (Maclaurin series to x = 6, the asymptotic
expansion truncated at its smallest term beyond): 2.6e-16 absolute, 5.0e-16 relative at
4786 points over [0, 40). It replaced A&S 7.3.32/7.3.33, which was 2.2e-3 off, jumped 1.6e-3
at its x = 1 seam and returned NaN from x = 1e10.

### Zernike Radial Polynomial (2.15.1)
Rₙᵐ(ρ) = (−1)ᵏ ρᵐ Pₖ^(m,0)(1 − 2ρ²), k = (n − m)/2, with the Jacobi polynomial from its
three-term recurrence (A&S 22.7.1), β = 0 and c = 2j + m:
2j(j + m)(c − 2) Pⱼ = (c − 1)[c(c − 2)x + m²] Pⱼ₋₁ − 2(j + m − 1)(j − 1)c Pⱼ₋₂,
P₀ = 1, P₁ = (m + 1) − (m + 2)ρ². Within 1.4e-15 of exact rational arithmetic through n = 60,
and Rₙᵐ(1) = 1 exactly through n = 200. The explicit factorial series it replaced overflowed
i64 from n = 21.

### Anti-Reflection Ideal Index
n_coat = √(n₁ n₂)

### Quarter-Wave Thickness
t = λ / (4n)

### Absorbing Multilayers — complex-index TMM (`multilayer_rta`, 2.10.0)
The convention is ñ = n + ik with k ≥ 0 absorbing, and fields ∝ e^{i(kz−ωt)}.
β = n₀ sin θ₀ and q_j = ñ_j cos θ_j = √(ñ_j² − β²).

**Admittances:** η = q (s) or ñ²/q (p).

**Characteristic matrix** of layer j:
M_j = [[cos δ, −i sin δ/η], [−iη sin δ, cos δ]], with δ = 2πq_j d_j/λ.

**The stack vector** is built from the substrate forward,
[B; C] = M₁⋯M_q [1; η_sub].

**Results:**
- R = |(η₀B − C)/(η₀B + C)|²;
- T = 4η₀ Re η_sub/|η₀B + C|², the flux into the substrate;
- A = 4η₀ Re(BC* − η_sub)/|η₀B + C|², the power the layers absorb;
- R + T + A = 1. A is not formed as this difference: it is summed from the flux
  each absorbing layer (2nk ≠ 0) removes, so a lossless stack gives A = 0 exactly.

**Implementation:**
- cos δ and sin δ/q are even in q, and q² needs no root, so layers have no
  branch cut and no q = 0 singularity. sin δ/q = (2πd/λ) sinc δ near δ = 0.
- Only the substrate takes a branch: the principal root, Im q ≥ 0.
- q² = (n − n₀)(n + n₀) + (n₀ cos θ₀)² − k² + 2ink: algebraically ñ² − β², but exact
  for a medium index-matched to the incident one, even at grazing.
- p starts from [1/η; 1], so a substrate at exactly its critical angle is finite.
- Each layer is scaled by e^{−|Im δ|} and the vector by exact powers of 2⁻²⁵⁶.
  Opaque layers therefore underflow T to 0 instead of overflowing the matrix; the
  test cases include 10 µm of gold (T = 1.87e−249) and 800 layers.

**Limits and refusals:**
- Each absorbing layer's share of A is a difference of fluxes, so A is accurate to
  a few 1e−16 of the incident power per absorbing layer, not relative to itself.
- R and T carry a few ulps per layer. Through a strongly attenuating stack T is
  conditioned by its own exponent, up to ~8e−16 · Σ Im δ relative: 3e−14 at
  Σ = 182 and 2e−13 at Σ = 640. The substrate and absorbed fluxes are carried in
  the scaled frame, not restored by one large exp.
- Every n and k must be finite and in [0, 2¹⁰⁰], with max(n, k) ≥ 2⁻¹⁰⁰ and
  n₀ ∈ [2⁻¹⁰⁰, 2¹⁰⁰]. Every accepted |ñ| therefore lies within [2⁻¹⁰⁰, 2¹⁰¹],
  where no square leaves the double range.
- cos θ₀ near grazing is computed as sin(π/2 − |θ|), with π/2 split into its
  double part and remainder.
- A layer phase past 2⁴² rad is refused, because an input's last bit would move it
  by 5e−4 rad.

### Mueller/Stokes Formalism
S' = M · S (4x4 matrix times 4-vector)

## Diffractive Optics (`wave_doe`, 2.9.0)

### Grating equation
n_out sin θ_m = n_in sin θ_in + mλ/Λ. An order with |sin θ_m| > 1 is evanescent,
reported as `PK_ERR_TIR`: for order 0 that is total internal reflection, which is how
`ray_snell` reports it. A grazing order (|sin| = 1) counts as propagating.

### Scalar efficiencies (thin elements, the Fourier coefficients of the profile)
| Element | η_m |
|---|---|
| Blazed (sawtooth, phase depth α waves) | sinc²(α − m) |
| N-level staircase (levels at 2πα j/N) | sinc²(m/N) · [sin π(α − m) / (N sin(π(α − m)/N))]² |
| Binary phase (depth δ waves over duty D) | η₀ = 1 − 4D(1 − D) sin²πδ where 4D(1 − D) ≤ ½, else cos²πδ + (1 − 2D)² sin²πδ;  η_m = [2 sin πδ · sin πmD / (πm)]² |
| Binary amplitude (open fraction D) | η₀ = D²,  η_m = [sin πmD / (πm)]² |
| Dammann (0/π, even, transitions x_k ∈ (0, ½)) | c₀ = (−1)^J + 4Σ(−1)^{k+1}x_k,  c_m = (2/πm) Σ(−1)^{k+1} sin 2πm x_k,  η = c² |

sinc x = sin πx/(πx). The off-design depth of a surface-relief blaze in air is
α = M(λ₀/λ)(n(λ) − 1)/(n(λ₀) − 1). At design, a staircase puts sinc²(1/N) in order 1:
40.5%, 81.1%, 95.0% and 98.7% for N = 2, 4, 8 and 16. The published Dammann designs
reach 66.4% (1×3) and 77.4% (1×5). sin πx is evaluated with x reduced exactly, so
integer x gives exactly 0. The numerator sin π(α − m) is formed as ±sin πα, and the
Dirichlet denominator carries α − m with its exact rounding error (TwoSum). That way a
weak grating (α ≈ 10⁻⁶) and a staircase near α = kN keep their relative accuracy.
m is reduced modulo N in integers first. α and m past 2⁵² are refused.

### Diffractive lens
φ(r) = −sign(f)(2π/λ₀)(√(f² + r²) − |f|) exactly (paraxially −πr²/(λ₀f)), formed
without cancellation. Zone j ends at r_j = √(2jλ₀|f| + (jλ₀)²).
f(λ) = f₀λ₀/(mλ). Abbe number V = λ_d/(λ_F − λ_C) = −3.4534 for the d, F and C lines.
Hybrid achromat: φ_r = P V_r/(V_r − V_d), φ_d = −P V_d/(V_r − V_d), about 5% diffractive
with a crown.

### Volume holograms (Kogelnik 1969)
β = 2πn/λ, K = 2π/Λ, c_R = cos θ, c_S = cos θ − (K/β) cos φ,
ϑ = K cos(φ − θ) − K²/(2β), κ = πn₁/λ. TM multiplies κ by |r̂·ŝ|, which is
|β − K cos(φ − θ)| / √(β² − 2βK cos(φ − θ) + K²) with σ = ρ − K. That is Kogelnik's
eqs. (78)–(90), equal to cos 2(θ_B − φ) at Bragg. Taking cos 2(θ − φ) at the incidence
angle instead is 0.4% of η off at 4 mrad of detuning.

K and −K are the same fringes. The order nearer Bragg is taken: the sign of K that
makes K cos(φ − θ) ≥ 0. So slant φ + π and the mirror incidence −θ_B behave as the
physics says.
- Transmission (c_S > 0): ν = κd/√(c_R c_S), ξ = ϑd/(2c_S), η = [(ν/w) sin w]² with
  w = √(ν² + ξ²). Since ν/w ≤ 1 in rounding too, η ≤ 1.
- Reflection (c_S < 0): ν = κd/√(c_R|c_S|), ξ = ϑd/(2|c_S|), η = ν²/(ν² + F), with
  F = (s/sinh s)² for s² = ν² − ξ² > 0, and (q/sin q)² for q² = ξ² − ν².

Bragg: |cos(φ − θ_B)| = λ/(2nΛ). The entering root nearest the normal is returned;
a tie goes to the side of sin φ, so θ_B(−φ) = −θ_B(φ).

Refused:
- grazing geometry (c_R ≤ 2⁻⁵⁰, c_S = 0, σ = 0);
- a sine argument the doubles do not resolve to 2⁻¹¹ rad against max(w, 1), where the
  uncertainty of w² is ν²ε_ν + (|ξ| + δξ)δξ;
- inside a reflection band, an η whose propagated relative error passes 2⁻¹¹, or a band
  edge within the uncertainty of s². Validity: Klein Q = 2πλd/(nΛ²) ≫ 1, n₁ ≪ n, lossless,
two waves.

## Gaussian Beams (`wave_beam`, 2.6.0)

⚠ **Conventions**, stated because sources disagree on every one of them:
time dependence e^{+iωt} (Siegman; Saleh & Teich), so the omitted carrier is
e^{−ikz}; q = z + i·z_R with z from the waist, positive downstream; w is the 1/e²
**intensity** radius; `wavelength` is the wavelength in the medium, λ₀/n; ABCD
matrices act on (height, **real** slope), so det = n_in/n_out.

### TEM00
z_R = π w₀² / λ,  w(z) = w₀ √(1 + (z/z_R)²),  1/R(z) = z / (z² + z_R²),
ψ(z) = atan(z/z_R),  θ = λ / (π w₀),  I(r, z) = (2P / π w²) e^{−2r²/w²}.
Power inside radius a: 1 − e^{−2a²/w²} (computed with Kahan's expm1 identity).

### Real beams (ISO 11146)
W(z) = W₀ √(1 + (z M² λ / π W₀²)²),  M² = π W₀ θ / λ,  BPP = W₀θ = M² λ / π.
Second-moment radius W = 2σ, σ² = Σ I (x − x̄)² / Σ I.

### q Parameter and ABCD Propagation
1/q = 1/R − i λ / (π w²),  q' = (A q + B) / (C q + D),  λ' = λ · (AD − BC).
Gouy phase through an element: Δψ = −arg(A + B/q) — 0 for B = 0 with A > 0 (lens, mirror,
interface), π for B = 0 with A < 0 (an inverting relay: 4f telescope, 2f–2f imaging).
Elements: free space [[1, d], [0, 1]]; thin lens [[1, 0], [−1/f, 1]]; mirror
[[1, 0], [−2/R, 1]] (R > 0 concave); curved interface [[1, 0], [(n₁ − n₂)/(n₂R), n₁/n₂]]
(R > 0 with the centre downstream).

### Resonator Eigenmode (Kogelnik & Li 1966)
For a round trip [[A, B], [C, D]] with AD − BC = 1 and |A + D| < 2:
1/q = (D − A)/(2B) − i √(4 − (A + D)²) / (2|B|).
Edges of stability (|A + D| → 2: confocal, concentric, planar) select no unique mode — a
symmetric confocal round trip is −I — and are refused within 1e-12·(|A| + |D|).

### Mode Overlap
η = 4 / ((w₁/w₂ + w₂/w₁)² + (π w₁ w₂ / λ)² (1/R₁ − 1/R₂)²) = 4 Im q₁ Im q₂ / |q₁ − q₂*|².

### Hermite-Gaussian and Laguerre-Gaussian Modes (unit power)
HG_mn: u = (√2/w) φ_m(√2x/w) φ_n(√2y/w) e^{−ik(x²+y²)/2R} e^{i(m+n+1)Ψ},
φ_k(t) = H_k(t) e^{−t²/2} / √(2^k k! √π).
LG_pl: u = √(2 p! / π (p+|l|)!) (1/w) s^{|l|/2} L_p^{|l|}(s) e^{−s/2}
e^{−ikr²/2R} e^{−ilφ} e^{i(2p+|l|+1)Ψ},  s = 2r²/w².
Ψ is the accumulated Gouy phase. LG₀,±₁ = (HG₁₀ ∓ i HG₀₁)/√2;
LG₁₀ = −(HG₂₀ + HG₀₂)/√2. M²: HG_mn → (2m+1, 2n+1); LG_pl → 2p + |l| + 1.
Recurrences: H_{k+1} = 2x H_k − 2k H_{k−1} (A&S 22.7.13);
(k+1) L_{k+1}^α = (2k+1+α−x) L_k^α − (k+α) L_{k−1}^α (A&S 22.7.12).

### Orbital Angular Momentum
e^{−ilφ} in this time convention carries +lħ per photon. Angular-momentum flux
l P / ω = l P λ₀ / (2π c). Spiral phase plate step h = l λ / (n_rel − 1).

## Vectorial Focusing (`wave_focus`, 2.13.0)

### Richards-Wolf integrals
An aplanatic lens of focal length f, NA = n₂ sin α, fed a collimated field E₀ g(h) at the
height h = f sin θ, in e^{−iωt}, z from the geometric focus, e^{ikf} dropped:
W(θ) = g √cos θ sin θ e^{ikz cos θ},  k = 2π n₂/λ₀,  x = kρ sin θ,
I₀₀ = ∫₀^α W (1 + cos θ) J₀(x) dθ,  I₀₁ = ∫ W sin θ J₁(x),  I₀₂ = ∫ W (1 − cos θ) J₂(x),
I_ρ = ∫ W cos θ J₁(x),  I_z = ∫ W sin θ J₀(x),  I_φ = ∫ W J₁(x).
With A = (kf/2) √(n₁/n₂) E₀:
x-polarized: E = −iA (I₀₀ + I₀₂ cos 2φ, I₀₂ sin 2φ, −2i I₀₁ cos φ);
y-polarized: E = −iA (I₀₂ sin 2φ, I₀₀ − I₀₂ cos 2φ, −2i I₀₁ sin φ);
a Jones vector (a, b) is their sum with weights a and b;
radial (E₀ g ρ̂): E = −2A I_ρ ρ̂ − 2iA I_z ẑ;  azimuthal (E₀ g φ̂): E = −2A I_φ φ̂.
The overall sign is Kirchhoff's: the kernel e^{ikd}/(iλd) (Goodman) puts −i e^{ikf} πa²E₀/(λf)
at a thin lens's focus, and the converging wave +E₀ (f/|z|) e^{ik(f+z)} before it.
Pupils: g = 1, e^{−h²/w²}, or (h/w) e^{−h²/w²}, w the 1/e² intensity radius. A
Gaussian beam's wavefront curvature 1/R adds the pupil phase k₁ h²/(2R), and moves the
focus by (n₁/n₂) f²/R at low NA.
Checks: uniform I₀₀(0, 0) = (2/3)(1 − cos^{3/2} α) + (2/5)(1 − cos^{5/2} α); at low NA
E_x(0) → −i π a² √(n₁/n₂) n₂/(λ₀ f) (Fraunhofer's A/λf in air), |E(ρ)|² → |E(0)|² (2J₁(v)/v)²
with v = kρ sin α, and |E(0, z)|² → |E(0)|² sinc²(u/4) with u = kz sin² α; a Gaussian pupil at
low NA gives the paraxial beam E₀ q_L/(q_L + f + z) e^{ikz} on the axis, 1/q_L = −1/f + 2i/(kw²);
∇·E = 0; Parseval, ∫|E|² dA over the focal plane = (n₁/n₂) 2π f² ∫ |g|² sin θ dθ for every
polarization.
Novotny & Hecht, *Principles of Nano-Optics* §3.6; Youngworth & Brown, Opt. Express 7, 77
(2000).

## Nonlinear Optics (`wave_nonlinear`, 2.15.2)

SI throughout; λ is the fundamental's vacuum wavelength.

### Second-harmonic generation (plane waves, undepleted pump)
```
Δk  = k(2ω) - 2k(ω) = 4π (n(2ω) - n(ω))/λ
l_c = π/|Δk|            Λ_QPM = 2 l_c            (Fejer et al. 1992)
d_m = (2/(mπ)) sin(mπD) d                         (order m, duty D)
η   = I(2ω)/I(ω) = 8π² d_eff² L² I(ω) sinc²(ΔkL/2) / (ε0 c n(ω)² n(2ω) λ²)
```
From dA₂/dz = (iω₂d_eff/(n₂c)) A₁² e^{iΔkz} with I = 2nε₀c|A|² (Boyd ch. 2). The undepleted η
overstates the phase-matched tanh²(√η) by a fraction 2η/3. sinc² = 1/2 at |ΔkL/2| = 1.3915574.

### Kerr effect
```
n = n0 + n2 I            n2 = 3 χ(3)/(4 n0² ε0 c)           (Boyd eq. 4.1.19)
B = (2π/λ) Σ n2_j I_j L_j                                   (the nonlinear phase of a path)
δω(t) = -(2π/λ) n2 L dI/dt        δω_max = √2 e^{-1/2} φ_max/T0 = 0.8578 φ_max/T0
P_T = N_c λ²/(8π² n0 n2) = 1.8623 λ²/(4π n0 n2),  N_c = 11.70089652   (Townes)
P_G = 1.8962 λ²/(4π n0 n2)                                  (Gaussian beam, Fibich & Gaeta 2000)
```
δω_max is for I = I₀ exp(-t²/T₀²). N_c is the norm of the ground state of ΔR − R + R³ = 0; the
suite shoots it from that equation.

## Negative-Index Media (`wave_nim`, 2.15.2)

Time dependence e^{-iωt}; passive media have Im ε, Im μ ≥ 0. Wavevectors in units of k0.
```
n = √ε √μ (principal roots)  ⇒  Im n ≥ 0,  Re n < 0 ⇔ arg ε + arg μ > π
z = √μ/√ε,  Re z ≥ 0,  n = ε z
ε_Drude = ε∞ - ωp²/(ω² + iγω)
χ_Lorentz = f ω0²/(ω0² - ω² - iγω)
μ_SRR = 1 - F ω²/(ω² - ω0² + iγω)        (Pendry et al. 1999; Re μ = 0 at ω0/√(1-F))
q = √(εμ - kx²),  Im q ≥ 0, and for real q, Re(q/μ) ≥ 0
Y = q/μ (s),  q/ε (p);   r = (Y1 - Y2)/(Y1 + Y2);   t_s = 2Y1/(Y1+Y2);   t_p = t_H z2/z1
```
The slab (vacuum both sides), φ = q₂k₀d, m = μ (s) or ε (p), S = Y1 + Y2, P = Y1² − Y2²:
```
t = 1/[e^{iφ} - (i/2)(S²/Y1) m k0d sinc φ]        r = -(i/2)(P/Y1) m k0d sinc φ · t
μ² P = μ(μ - ε) - kx²(μ - 1)(μ + 1)               (s; ε and μ exchanged for p)
T = t e^{i q1 k0d}  (= 1 for ε = μ = -1, every kx: Pendry 2000)
k_max = ln(2/δ)/d   (ε = μ = -1 + iδ, |T| ≈ 1/2; Smith et al. 2003)
```
The P form makes S exactly 0 at the lens. The paraxial Veselago image of a point a in front
of a slab of index n < 0 lies d/|n| − a behind it (exact at n = −1), after a focus a|n| inside.

## Spectral

### Planck's Law
L(λ,T) = 2hc² / (λ⁵(exp(hc/λkT) - 1))

### Wien's Law
λ_max = b/T where b = 2.898 x 10⁻³ m K

### Photon Energy
E = hc/λ

### CIE XYZ
X = ∫ S(λ) x̄(λ) dλ (similarly Y, Z)

### XYZ to xyY
x = X/(X+Y+Z), y = Y/(X+Y+Z)

### CCT from Chromaticity (McCamy)
CCT = 449n³ + 3525n² + 6823.3n + 5520.33 where n = (x - 0.3320)/(0.1858 - y)

### Luminance (Rec. 709)
Y = 0.2126R + 0.7152G + 0.0722B

### Photometry (`spectral_photometry`)
Φ_v = K_m Σ S(λ)V(λ) Δλ with K_m = 683 lm/W; scotopic Φ'_v = K'_m Σ S(λ)V'(λ) Δλ with
K'_m = 1700 lm/W. Both sum over 380, 385 … 780 nm, with Δλ = 5 nm, reading S through `spd_at`.
The efficacy is K_m Σ SV/Σ S over the same points.

### Colour Rendering Index (CIE 13.3)
The reference is a Planckian radiator below 5000 K and CIE daylight at or above it, at the
test source's CCT. Each test colour sample i = 1–8 is rendered under both, in CIE 1960
(u, v), with c = (4 − u − 10v)/v and d = (1.708v + 0.404 − 1.481u)/v. The von Kries
adaptation of the test sample is then

    c′ = (c_r/c_k) c_ki,   d′ = (d_r/d_k) d_ki
    u′ = (10.872 + 0.404 c′ − 4 d′)/(16.518 + 1.481 c′ − d′),   v′ = 5.520/(16.518 + 1.481 c′ − d′)

In CIE 1964 W*U*V*: W* = 25 Y^(1/3) − 17, with Y scaled so that the source's own Y is 100;
U* = 13 W*(u − u_r) and V* = 13 W*(v − v_r).
R_i = 100 − 4.6 ΔE, and Ra is the mean of R₁…R₈. `spectral_band_similarity` is a different
and much weaker 8-band energy comparison, renamed in 2.2.7 so it stops claiming to be this.

### Fluorescence (`spectral_fluor`, 2.15.0)
Spectra are `Spd`s, point samples per nm; an integral over one is Σ samples × step.

**Photons and energy.** N(λ) = P(λ)·λ·10⁻⁹/(hc) photons s⁻¹ nm⁻¹ for P in W nm⁻¹, with the exact
CODATA h and c.

**Two kinds of spectrum.** An emission spectrum is a density: per cm⁻¹ it is λ²/10⁷ times its value
per nm. An excitation or absorption spectrum (absorptance, ε, a corrected excitation scan) is a
response per photon at λ, with no per-nm unit; it peaks at the same point on either scale.

**A band Gaussian in energy**, centred on ν̃₀ = 10⁷/λ₀ cm⁻¹ with σ = FWHM/(2√(2 ln 2)):

    profile (excitation, absorption):  P(λ) = exp(−(ν̃ − ν̃₀)²/(2σ²)),   ν̃ = 10⁷/λ
    density (emission, unit area):     S(λ) = (1/(σ√(2π))) exp(−(ν̃ − ν̃₀)²/(2σ²)) · ν̃/λ

The profile peaks at λ₀. The density peaks per cm⁻¹ at ν̃₀, and per nm at the maximum of g(ν̃)ν̃²,
ν̃* = (ν̃₀ + √(ν̃₀² + 8σ²))/2. That is blue of λ₀: a 490 nm band 2500 cm⁻¹ wide peaks at 487.376 nm.

**Peak.** The parabola through ln y of the largest sample and its two neighbours, against
ν̃ = 10⁷/λ (unevenly spaced). For three points:

    x* = x₂ − ½ [(x₂ − x₁)²(y₂ − y₃) − (x₂ − x₃)²(y₂ − y₁)] / [(x₂ − x₁)(y₂ − y₃) − (x₂ − x₃)(y₂ − y₁)]

This is exact for a profile, and for a density taken per cm⁻¹. A density taken per nm is
within 4e-4 of a step, for centres of 250–1200 nm, widths of 1000–6000 cm⁻¹ and steps of 0.5–10 nm.
A parabola in λ was off by 0.3–0.7% of a 5 nm step. The fit is NaN when:
- the maximum is on the first or last sample;
- two samples share it;
- it equals a neighbour (a flat top).

It smooths nothing, so noise on the top three samples moves it.

**Stokes shift:**
- in nm, λ_em − λ_ex from the per-nm peaks;
- in cm⁻¹, 10⁷/λ_ex (the excitation peak as it stands) − ν̃_em (the emission's per-cm⁻¹ peak);
- in eV, the cm⁻¹ value × hc·100/e (1 eV = 8065.544 cm⁻¹).

Taken as photons rather than power, the emission peaks per cm⁻¹ about σ²/ν̃₀ further red.

**Quantum yield:** Φ = k_r/(k_r + k_nr). By the comparative method (IUPAC, Brouwer 2011):

    Φ = Φ_ref (F/F_ref) (f_ref/f) (n/n_ref)²,   f = 1 − 10^(−A)

F is in photons, and 1 − 10^(−A) comes from its Taylor series in A ln 10 below 1. The method
still needs A < 0.1: f corrects the absorbed fraction, not inner-filter effects.

**Donaldson matrix**, on the grid λ_k = start + k·step:

    M[o][i] = R(λ_i)[o = i] + Φ a(λ_i) λ_i E(λ_o) step / W,   W = Σ_k E_k λ_k step_E
    out(λ_o) = Σ_i M[o][i] in(λ_i)

A column returns Φa photons per photon in: Σ_o (M[o][i] − R[o = i]) λ_o/λ_i = Φ a(λ_i). It
returns Φ a λ_i Σ E/Σ Eλ of the energy in. The luminescence is rank one (Kasha, Vavilov).
FLUOR_DOWN zeroes o < i.

**Förster transfer:**

    E = 1/(1 + (r/R₀)⁶)   r = R₀((1 − E)/E)^(1/6)   E = 1 − τ_DA/τ_D   k_T = (1/τ_D)(R₀/r)⁶
    R₀⁶ = 9000 ln 10 κ² Φ_D J/(128 π⁵ N_A n⁴)   → R₀ = 0.0210842 (κ² Φ_D J n⁻⁴)^(1/6) nm
    J = Σ F_D ε_A λ⁴ / Σ F_D   (F_D in photons, ε_A in M⁻¹ cm⁻¹, λ in nm)

The prefactor is (9000 ln 10/(128 π⁵ N_A) × 10¹⁴)^(1/6) nm, against Lakowicz's 0.211 Å and IUPAC's
2.108×10⁻² nm.

### The CIE 2006 Physiological Observer (`spectral_cie2006`, 2.15.2)
Field f in degrees (1–10), age A in years (20–80); CIE 170-1:2006 as the TC 1-97 calculator
computes it.
```
D_mac = 0.485 e^{-f/6.132}   D_LM = 0.38 + 0.54 e^{-f/1.333}   D_S = 0.30 + 0.45 e^{-f/1.333}
        (each rounded half away from zero to 3 decimals)
D_ocul = (1 + 0.02(A - 32)) D_ocul,1 + D_ocul,2        A < 60
       = (1.56 + 0.0667(A - 60)) D_ocul,1 + D_ocul,2   A >= 60
q_i = (1 - 10^{-D_i A_i(λ)}) 10^{-D_mac M(λ)/0.35 - D_ocul(λ)}     e_i = q_i λ
```
Each normalized to a peak of 1 (from 1-nm data: within 6.4e-6 for L, 3.4e-5 for S, and for M
4.5e-6 in quanta but 8.0e-5 in energy, of the calculator's 0.1-nm peak). At exactly 2° and 10°,
age 32, the energy fundamentals are the published tables, as the calculator returns them (the
model departs from them by up to 2.8e-4 between their 5-nm rows). CIE 170-2:2015 XYZ from the
energy fundamentals:
```
2°:  x̄ = 1.94735469 l̄ - 1.41445123 m̄ + 0.36476327 s̄   ȳ = 0.68990272 l̄ + 0.34832189 m̄   z̄ = 1.93485343 s̄
10°: x̄ = 1.93986443 l̄ - 1.34664359 m̄ + 0.43044935 s̄   ȳ = 0.69283932 l̄ + 0.34967567 m̄   z̄ = 2.14687945 s̄
```

## Lens

### Thin Lens
1/f = 1/dₒ + 1/dᵢ

### Magnification
M = -dᵢ/dₒ

### Lensmaker's Equation
1/f = (n-1)(1/R₁ - 1/R₂)

### Thick Lens
1/f = (n-1)[1/R₁ - 1/R₂ + (n-1)d/(nR₁R₂)]

### Optical Power
P = 1/f (diopters when f in meters)

### f-Number
N = f/D

### Numerical Aperture
NA = n sin θ

### Diffraction Limit
θ = 1.22 λ/D

### Airy Disk Radius
r = 1.22 λ N

### Field of View
FOV = 2 arctan(s / 2f)

### MTF Cutoff
f_c = 1 / (λN)

### Seidel Aberrations
S₁ (spherical), S₂ (coma), S₃ (astigmatism), S₄ (field curvature), S₅ (distortion)

For a thin lens in air with the stop at the lens — shape factor q and conjugate
factor p below, h the marginal ray height, H the Lagrange invariant — these are
Welford's sums (*Aberrations of Optical Systems*, thin-lens chapter). They are the
most-repaired formulas in the library (2.2.6, 2.2.8, 2.4.6, 2.5.0):

S₁ = (h⁴φ³/4) · [ (n+2)/(n(n-1)²) q² + 4(n+1)/(n(n-1)) qp + (3n+2)/n p² + n²/(n-1)² ]

S₂ = −(h²φ²H/2) · [ (n+1)/(n(n-1)) q + (2n+1)/n p ]

S₃ = H²φ,  S₄ = H²φ/n,  S₅ = 0

`lens_seidel_coefficients` returns them per unit aperture and field:
`spherical` = S₁/h⁴, `coma` = −S₂/(h²H) = (φ²/2)·[…], `astigmatism` = S₃/H² = φ,
`field_curvature` = S₄/H² = φ/n, `distortion` = 0. The sign on `coma` is the one
the function has always had; physically, **`coma` < 0 is a flare pointing away
from the axis**, the ordinary coma of a biconvex singlet.

What they predict, each checked against `trace_sequential` (below):

| Quantity | Formula | Where |
|----------|---------|-------|
| Longitudinal SA, z_paraxial − z_marginal | S₁/(2u′²), u′ = hφ → h²𝔅/(8f) | `lens_longitudinal_spherical_aberration` |
| Wavefront aberration at paraxial focus | −S₁/8 → −h⁴𝔅/(32f³) | `optical_path_difference`, `opd_fan` |
| Tangential coma, field angle θ | −(3/2) · `coma` · h²θf | — |

with 𝔅 = (3n+2)/n + n²/(n-1)², the bracket at q = 0, p = −1 (equiconvex, object at
infinity): 13.333 at n = 1.5. **`lens_longitudinal_spherical_aberration` is the
same bracket, not a separate formula** — it disagreed with S₁ until 2.4.6.

**Two kinds of check, and each is blind to what the other sees.**

- *The bracket's shape.* With p = −1 the spherical-minimum "best-form" shape is
  q = 2(n²−1)/(n+2) = **0.7143 at n = 1.5** (0.8667 / 1.0216 / 1.1789 at 1.6–1.8),
  and the coma-free "aplanatic" shape is q = **0.80 at n = 1.5**. A bracket that
  does not reproduce both is wrong, whatever it was copied from. But an argmin and
  a zero crossing depend only on the RATIOS of the terms inside the bracket, so
  both are blind to the multiplier in front of it.
- *The magnitude.* tests/lens.tcyr traces an equiconvex singlet (radii ±R, 1
  thick) and compares code/traced. The residual is lens thickness, which thin-lens
  theory leaves out, so it shrinks as R grows; a wrong multiplier would not:

  | n = 1.5 | R = 100 | R = 200 | R = 400 |
  |---------|---------|---------|---------|
  | LSA | 1.0047 | 1.0024 | 1.0012 |
  | S₁/h⁴ | 1.0047 | 1.0024 | 1.0012 |
  | tangential coma | 1.0159 | 1.0082 | 1.0041 |

⛔ **From 2.4.7 to 2.4.9 this page published φ³·n/(4(n−1)²) and φ²·1/(2(n−1)) as
the multipliers**, and called the two shape checks "the reason to trust these
rather than the algebra". They were wrong: `spherical` came out n/(n−1)² too large
(6× at n = 1.5), `coma` 1/(n−1) too large (2×), and LSA — which also divided by φ
where it needed φ² — f(n−1)²/n too small (16.7× at f = 100, and scaling as 1/f²).
Four audits of the bracket passed over them because every check was a shape check
and every value pin was derived from the code. Fixed in 2.5.0, found by the 2.4.8
audit's critic, confirmed against the tracer before any change was made.

### Wavefront Aberration (OPD)
W(ray) = [OPL to the last surface + n′·|Q − P|] − [OPL of the chief ray to P]

P is the chief ray's intercept with the image plane and Q is where the ray leaves
the last surface. The leg Q → P counts negative when the ray travels away from P
(a virtual image). **Every ray must end at the SAME point.** Through 2.4.9 each
ended at its own image-plane intercept, which subtracts h·dW/dh from W: −3W for
spherical aberration, sign flipped. The straight leg Q → P is not the ray's own
path; the error is second order in the ray's angular deviation from QP.

Independent check (tests/ray_simulate.tcyr): the transverse ray error at the image
plane equals f·dW/dh (Hamilton), measured to 0.01–0.32% for h = 1..4 on the
singlet above. The 2.4.9 form gives −0.333 there.

### Wavefront Aberration Coefficients (2.7.0)
From the Seidel sums at marginal height h and Lagrange invariant H (H = hθ > 0 for an
object at infinity with the field on +y, stop at the lens), in
`optical_path_difference`'s sign (ray OPL − chief OPL):

W₀₄₀ = −S_I/8,  W₁₃₁ = +S_II/2,  W₂₂₂ = −S_III/2,  W₂₂₀ = −(S_III + S_IV)/4,  W₃₁₁ = +S_V/2

Welford's W has the opposite overall sign, and his H = n′u′η′ is NEGATIVE for an
image on +y, so the terms even in H flip against his relations and the terms odd in H
(W₁₃₁, W₃₁₁) keep his sign. The first 2.7.0 cut flipped all five; W₁₃₁ then disagreed
in sign with the traced OPD, and an OTF phase conjugated the other way hid it end to end.

W(x, y) = W₀₄₀r⁴ + W₁₃₁yr² + W₂₂₂y² + W₂₂₀r² + W₃₁₁y at the field edge, (x, y)
normalised to the pupil radius. W₂₂₀ carries the sagittal field curvature
(S_III + S_IV); W₂₂₂ + W₂₂₀ the tangential (3S_III + S_IV)/4. tests/lens_otf.tcyr pins
W₀₄₀ to the traced OPD at the pupil edge (0.2% at R = 400) and W₁₃₁, signed, to the odd
part [W(+h) − W(−h)]/2 of a traced tilted fan (0.982 of the Seidel value at θ = 0.01).

### Aberrated OTF (pupil autocorrelation, 2.7.0)
OTF(v) = (1/π) ∬_overlap exp(ik[W(a − v) − W(a + v)]) dA, v = ν/ν_c, ν_c = 1/(λN)

The standard OTF (Goodman eq. 6-25, ISO 9334): the Fourier transform with kernel
e^(−2πiνx) of the PSF |FT{P}|² that `psf_from_wavefront` forms, P = exp(+ikW). A tilt
W₃₁₁y gives MTF_dl·exp(−2πi·W₃₁₁·2v) along y. (Goodman's eq. 6-31 form
W(a + v) − W(a − v) returns the conjugate; the first 2.7.0 cut used it.) The two unit
pupils are shifted by ∓v along the frequency direction (x: sagittal, y: tangential),
and the overlap is integrated exactly — y = √(1−v²)·sin t, then x across the chord —
with n-point Gauss-Legendre in each. That converges exponentially once n resolves the
phase: ~1e-12 at 8 nodes per wave of max|W(a − v) − W(a + v)| for v ≥ 0.02, and v < 0.02
wants 128. The caller's n is a minimum, raised from a bound on that difference:
Seidel min(Σ|Wᵢ|·span, 2v·Σ|Wᵢ|·max|∇|) with spans 1, 2, 1, 1, 2 and gradients 4, 3, 2,
2, 1; Zernike Σ 2|cⱼ|·√(n+1) (m = 0) or √(2(n+1)). Past 256 nodes (32 waves) it is
refused. With W = 0 it is (2/π)(acos v − v√(1−v²)).

Through focus (`lens_mtf_through_focus`, 2.15.1): a focus shift Δz is the pupil wavefront
W₀₂₀ρ² with W₀₂₀ = Δz/(8N²), and the MTF is |OTF| of that pupil by this same
autocorrelation, with the defocus as W₂₂₀ at the field edge. The defocused OTF reduces to a
one-dimensional integral, OTF(v) = (4/(πb)) ∫₀^√(1−v²) sin(b(√(1−y²) − v)) dy with
b = 8πW₀₂₀v/λ, which the suite uses as its reference (1e-12). The in-focus MTF times
|sinc(πW₀₂₀v)| that it replaced is not the defocused OTF at any defocus.

Polychromatic: OTF(ν) = Σ wᵢ·OTFᵢ(νλᵢN) / Σ wᵢ, summing the COMPLEX OTFs, so bands
where some wavelengths' contrast reverses cancel. `lens_mtf_polychromatic`'s real
mean of diffraction-limited MTFs equals it only while every OTF is real and ≥ 0.

### Shape Factor
q = (R₂ + R₁) / (R₂ - R₁)

### Conjugate Factor
p = (dᵢ - dₒ) / (dᵢ + dₒ)

### Petzval Sum
Σ 1/(nᵢfᵢ)

### Petzval Radius
R_p = -1/Σ

### Separated Thin Lenses
1/f = 1/f₁ + 1/f₂ - d/(f₁f₂)

### Depth of Field
DoF_near = Hd/(H + d - f), DoF_far = Hd/(H - d + f)

### Paraxial y-nu Trace
Refraction: nu' = nu - y phi
Transfer: y' = y + (t/n) nu

### Chromatic Aberration
Δf = f/V

### Third- and Fifth-Order Sums of a Surface Sequence (`lens_aberration`, 2.14.0)
For a `Prescription` and its paraxial marginal ray m and chief ray c (height at the first
vertex, nu = n u in object space), a ray is ρ⃗·m + H·c as a line in object space in (height,
direction tangent). So ρ⃗ is the fractional entrance-pupil coordinate and H the fractional
object height, or, for an object at infinity, the fractional tangent of the field angle.
ρ⃗ = (ρ sin φ, ρ cos φ), φ from +y, and H runs along the y of the rays passed in. ε is the ray's
intercept with the paraxial image plane minus the paraxial image point H·ȳ′. In Rimmer's
letters (J. Sasián, OPTI 517, "Higher-order aberrations"):

    ε_y = B cos φ ρ³ + F (2 + cos 2φ) ρ²H + (3C + Π) cos φ ρH² + E H³
        + B₅ cos φ ρ⁵ + (F₁ + F₂ cos 2φ) ρ⁴H + (M₁ + M₂ + M₃ cos² φ) cos φ ρ³H²
        + (N₁ + N₂ cos² φ) ρ²H³ + (5C₅ + Π₅) cos φ ρH⁴ + E₅ H⁵
    ε_x = B sin φ ρ³ + F sin 2φ ρ²H + (C + Π) sin φ ρH²
        + B₅ sin φ ρ⁵ + F₂ sin 2φ ρ⁴H + (M₂ + M₃ cos² φ) sin φ ρ³H²
        + N₃ sin 2φ ρ²H³ + (C₅ + Π₅) sin φ ρH⁴

Every coefficient is a length: the aberration at ρ = H = 1. ⚠ A term odd in H (F, E, F₁, F₂,
N₁–N₃, E₅) takes its sign from the chief ray, as the image point H·ȳ′ does. Read it against
the sign of ȳ′: with ȳ′ > 0, E < 0 is barrel distortion, and with ȳ′ < 0 it is E > 0.
`aberr_chief_ray` reads a positive field from opposite sides for the two kinds of object, as
lens design programs do. A positive object height is above the axis, so a positive lens images
it below. A positive field slope is a ray rising from below, so it images above.

**Seidel sums**, per surface (Welford). A = n(u + yκ), Ā likewise, κ the curvature,
H_L = y n ū − n u ȳ, and Δ is the change across the surface:

    S_I = −A² y Δ(u/n)   S_II = −A Ā y Δ(u/n)   S_III = −Ā² y Δ(u/n)
    S_IV = −H_L² κ Δ(1/n)   S_V = (Ā/A)(S_III + S_IV)
    B = S_I/(2n′u′), F = S_II/(2n′u′), C = S_III/(2n′u′), Π = S_IV/(2n′u′), E = S_V/(2n′u′)

with n′u′ the marginal ray's reduced slope in image space. These hold surface by surface, not
only in total.

**Buchdahl's method.** Use the height Y on each surface's tangent plane and n times the
direction tangent T as ray coordinates; transfer between surfaces is then exactly linear. A
ray's coordinates (A, B) against m and c, A = [r, c]/[m, c] and B = [m, r]/[m, c] with
[r₁, r₂] = y₁(nu)₂ − (nu)₁y₂, are therefore constant between surfaces. At the paraxial image
plane the ray's height is B·ȳ′, so

    ε = ȳ′ Σ_surfaces ΔB

exactly. The exact refraction, as tangent-plane height and n′T′ against the paraxial
refraction's, is

    ΔY = Y α + T β        Δ(n′T′) = Y γ + T δ
    β = tG/W   α = κβ   γ = (n′ − n)κ − n′κG/W   δ = n′(n s − κGt)/W − n

with s = 1/√(1 + T·T), t the axial depth of the hit, cos I = D·s where
D = √((1 − κY·T)² − κ²Y·Y(1 + T·T)), G = n′cos I′ − n cos I and W = n s + G(1 − κt). These
are expanded as truncated series in the invariants a = A·A, b = A·B, c = B·B of the incoming
ray. The changes are ΔB = (y Δ(n′T′) − n′u′ ΔY)/H_L and ΔA = (n′ū′ ΔY − ȳ Δ(n′T′))/H_L, as
A P + B Q.
- The linear parts of P and Q are the surface's Seidel terms.
- The quadratic parts, at the object-space (ρ, H), are its **intrinsic** fifth order.
- The **induced** fifth order is the cubic part's response to the third-order error already
  in the incoming A and B. With SPA, SQA, SPB, SQB the cubic sums of the surfaces before, the
  invariants move by
  δa = 2(a SPA + b SQA), δb = a SPB + b SQB + b SPA + c SQA and δc = 2(b SPB + c SQB), and
  the result is iP = SPA P₁ + SPB Q₁ + δP₁, iQ = SQA P₁ + SQB Q₁ + δQ₁.

With ε = ρ⃗ P + H⃗ Q, the letters are read off the coefficients p_k, q_k of a², ab, ac, b², bc
and c² in P and Q:

    B₅ = p_aa   F₁ = q_aa + p_ab/2   F₂ = p_ab/2   M₁ = q_ab   M₂ = p_ac   M₃ = p_bb
    N₁ = q_ac   N₂ = p_bc + q_bb   N₃ = p_bc/2   C₅ = q_bc/4   Π₅ = p_cc − q_bc/4   E₅ = q_cc

⚠ The split between surfaces follows from these variables. The system totals do not: they are
the expansion of a measured quantity.

Checks:
- **A 100-digit real-ray trace,** by 3D vector refraction. From it, by Richardson
  extrapolation: the system coefficients, each surface's whole contribution, and its intrinsic
  part from that surface alone.
- **Welford's sums** per surface.
- **A plate** (thickness d, index N) in a beam with marginal tangent u_m and chief tangent u_c.
  It displaces a ray of direction tangent T⃗ by ε = (d/N)T⃗((1 + k|T⃗|²)^(−1/2) − 1), with
  k = 1 − 1/N² and T⃗ = ρ⃗u_m + Hŷu_c. With A₃ = −(d/N)(k/2) and K = (d/N)(3k²/8), expanded:

      B = A₃u_m³   F = A₃u_m²u_c   C = A₃u_m u_c²   Π = 0   E = A₃u_c³
      B₅ = K u_m⁵   F₁ = 3K u_m⁴u_c   F₂ = 2K u_m⁴u_c   M₁ = M₃ = 4K u_m³u_c²   M₂ = 2K u_m³u_c²
      N₁ = N₃ = 2K u_m²u_c³   N₂ = 8K u_m²u_c³   C₅ = K u_m u_c⁴   Π₅ = 0   E₅ = K u_c⁵
- **An aplanatic surface:** B = F = B₅ = F₁ = F₂ = 0.
- **The library's own real trace:** what is left after the third and fifth order shrinks by
  2⁷ each time ρ and H halve.

## PBR

### Fresnel-Schlick
F(θ) = F₀ + (1 - F₀)(1 - cos θ)⁵

### IOR to F0
F₀ = ((n - 1) / (n + 1))²

### GGX/Trowbridge-Reitz NDF
D(h) = α² / (π((n h)²(α² - 1) + 1)²)

### Beckmann NDF
D(h) = exp(-tan²θ / α²) / (πα² cos⁴θ)

### Schlick-GGX Geometry
G₁(v) = (n v) / ((n v)(1 - k) + k)

### Smith Geometry
G(v, l) = G₁(v) G₁(l)

### Cook-Torrance
f = DFG / (4(n v)(n l))

### Lambert Diffuse
f_d = albedo / π

### Anisotropic GGX
D(h) = 1 / (π αₓ αᵧ ((h x/αₓ)² + (h y/αᵧ)² + (n h)²)²)

### Charlie Sheen NDF
D(h) = (2 + 1/α) sin^(1/α) θ / (2π)

### Clearcoat (GGX with fixed F0 = 0.04)
f_coat = D_coat F_coat G_coat,  where G_coat = 1/(4(n v)(n l))

G_coat is the Cook-Torrance denominator with no masking or shadowing (G = 1). It is not
Kelemen's visibility 1/(4(l·h)²), which the 2.15.0 doc claimed; that needs l·h.

(the 1/(4(n·v)(n·l)) factor lives inside G_coat — writing it again outside would
double-count it, which the implementation does not do)

### Subsurface Scattering (Burley Profile)
R(r) = (e^(-r/d) + e^(-r/3d)) / (8πdr)

With unit albedo it integrates to 1 over the plane. It has no finite value at r = 0 (it
diverges as 1/(4πdr)): `pbr_sss_profile_burley` answers +∞ there, and NaN for r < 0 or d ≤ 0.
Through 2.15.0 it returned 1/(2πd²) below r = 1e-15 and called that the limit.

### Subsurface Diffuse (Burley 2012)
f_ss = (1.25/π)(F_ss(1/(n·l + n·v) − ½) + ½), F_ss = (1 + (F_ss90 − 1)F_L)(1 + (F_ss90 − 1)F_V),
F = (1 − cos)⁵, F_ss90 = (l·h)²·roughness. `pbr_subsurface_diffuse` has no l·h argument and
takes it as 1. 2.15.1 corrected F_ss90 from roughness² and returns 0 for n·l or n·v ≤ 0.

### SSS Gaussian Profile
R(r) = (1 / (2πσ²)) exp(-r² / (2σ²))

### SSS Transmittance
T = exp(-σ_t d)

### Iridescence (Thin-Film Interference)
R = (r₀₁² + r₁₂² + 2r₀₁r₁₂ cos Φ)/(1 + r₀₁²r₁₂² + 2r₀₁r₁₂ cos Φ), Φ = 4πn_film d cos θ_film/λ,
with SIGNED Fresnel amplitudes, for s and for p, averaged (Born & Wolf 1.6.4). 1 at grazing and
wherever the film or the base totally reflects. Through 2.15.0 the amplitude product entered as
√(R₀₁R₁₂) and only s was modelled, so a vanishing soap film read 0.077 and a quarter-wave one 0.

### Henyey-Greenstein Phase Function
p(cos θ) = (1 - g²) / (4π(1 + g² - 2g cos θ)^(3/2))

NaN unless |g| < 1: past 1 it is negative, and at 1 it is a delta.

### Rayleigh Phase Function
p(cos θ) = 3(1 + cos²θ) / (16π)

### Volume Transmittance
T = exp(-σ_t d)

### Single Scatter Albedo
ω = σ_s / σ_t

### Importance Sampling GGX
θ = arctan(α √(ξ₁ / (1 - ξ₁)))
φ = 2π ξ₂

### Cosine-Weighted Hemisphere Sampling
pdf = (n l) / π

### Split-Sum Approximation
∫ f(v,l) Lᵢ dω = (∫ Lᵢ dω)(∫ f dω) -- scale + bias from BRDF LUT

## Atmosphere

### Rayleigh Cross-Section
σ(λ) = (8π³/3)(n² - 1)² / (N²λ⁴)

⚠ **n and N must describe the SAME air.** `(n - 1)` is proportional to number
density, so the two do not cancel — pairing an `n` quoted at one temperature with
an `N` at another compounds the error. prakash uses standard air throughout,
**15 °C and 101.325 kPa**: N = 2.5469e25 m⁻³ and n = 1.000277824, the index at
550 nm. ⛔ The textbook `n_air = 1.000293` is air at **0 °C**; prakash paired it
with a ~20 °C N until 2.4.5 and was 12% high in β and τ as a result.

### King Factor
F_K(λ) = (6 + 3ρₙ) / (6 - 7ρₙ), ρₙ = 0.0279 + 0.000174/λ² (λ in µm)

Air's molecules are not isotropic, and the air scatters F_K times the cross-section above: 1.050 at 400 nm,
1.049 at 700 nm. ⚠ **The formulas below are without it.** β, τ_R, the transmittance and the sky colours are
those of the simple cross-section, so τ_R is 7.6% below the published depth at 400 nm and 4.1% at 550 nm
(Bodhaine et al. 1999, Table 3). The functions with the factor are
`atm_rayleigh_cross_section_corrected`, `atm_rayleigh_scattering_coefficient_corrected` and
`atm_optical_depth_rayleigh_corrected`; the last is 3.0% below at 400 nm and 0.7% above at 550 nm, which is the
one n for the whole band.

### Rayleigh Scattering Coefficient
β(λ) = N σ(λ), or N F_K(λ) σ(λ) with the King factor

### Rayleigh at Altitude
β(λ,h) = β₀(λ) exp(-h / H_R)

### Rayleigh Phase Function
p(cos θ) = 3(1 + cos²θ) / (16π)

### Mie Scattering at Altitude
β_M(h) = β_M₀ exp(-h / H_M)

### Mie Phase (Cornette-Shanks)
p(cos θ) = (3(1 - g²)(1 + cos²θ)) / (8π(2 + g²)(1 + g² - 2g cos θ)^(3/2))

### Air Mass (Kasten & Young)
m = 1 / (cos θ + 0.50572(96.07995 - θ)^(-1.6364))

### Optical Depth (Rayleigh)
τ_R(λ) = β_R(λ) H_R, with β_R of either kind

### Atmospheric Transmittance
T(λ,θ) = exp(-(τ_R + τ_M) m(θ)), with the τ_R that has no King factor

### Scattering Angle
cos Θ = cos θ_s cos θ_v + sin θ_s sin θ_v cos(Δφ)
