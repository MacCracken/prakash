# Changelog

## [Unreleased]

## [2.16.0] - 2026-12-24 — correctly rounded colours, caller-owned results, the King factor said, cyrius 6.7.24

Five issues from consumers, all closed: three from soorat's port (the colours) and two from badal's reading of the
weather functions. Toolchain **cyrius 6.7.18 → 6.7.24**, hisab 3.4.1 → 3.6.0. No public name is gone, no signature
moves, and the bundles still compile from cyrius 6.6.13 up. `docs/guides/upgrading.md` has what a consumer sees.

Suite **14,653 → 15,015 assertions across 42 suites**, 0 failed. `cyrius audit` exits 0 with its bench section passing;
`deps --verify` 125/125; `#must_use` 587 → **590**, 0 lost; reference coverage 595/595. Benchmarks 195 → **197**.
`scripts/check-consumer-link.sh` passes with the pinned toolchain and with the stdlib and compiler of 6.6.13 and of 6.7.18.

### Added
- **`_into` forms of the seven colour conversions**: `wavelength_to_rgb_into`, `color_temperature_to_rgb_into`,
  `rgb_clamp_into`, `rgb_to_u8_into`, `xyz_to_linear_srgb_into`, `xyz_to_srgb_into`, `spd_to_srgb_into`. Each writes into
  24 bytes of the caller's, allocates nothing and returns a `PK_ERR_*` code; an error writes nothing. The heap that the
  allocating forms take is never freed, 24 bytes a call, which a renderer pays for every colour of every frame.
- **`atm_rayleigh_scattering_coefficient_corrected` and `atm_optical_depth_rayleigh_corrected`**: the sea-level
  coefficient and the depth with the King factor, beside `atm_rayleigh_cross_section_corrected`. The depth is 0.0977 at
  550 nm, 0.7% above Bodhaine et al. (1999), and 0.3495 at 400 nm, 3.0% below.

### Fixed — the colours are correctly rounded
- **`color_temperature_to_rgb`, `br_stellar_temperature_to_rgb`: green above 6,600 K was 3 to 10 parts in 10¹⁰ low.** The
  exponent was −0.07551484937, the Rust crate's literal; Tanner Helland's is −0.0755148492. The other six coefficients
  were his already. Narrowed to f32, about one temperature in a hundred there gave the f32 below.
- **The same two functions and `wavelength_to_rgb` give each channel's exact value, rounded once.** They were up to 9 ulp
  off for a temperature above 2,500 K, up to 3 ulp for a wavelength, and 4,156 ulp for blue at 1,905 K, next to its zero.
  Checked on 150,000 seeded temperatures and 150,000 wavelengths against 70-digit decimals and exact rationals: all
  900,000 channels are the nearest double, on x86_64 and, under qemu, on aarch64. `src/error.cyr` states the two limits
  of that: an exact value within about 2⁻⁴⁴ ulp of a midpoint, and the immediate neighbourhood of blue's zero.
- **`spectrum_strip` and `spectrum_strip_range` paint `wavelength_to_rgb`'s colours.** They had a copy of the formula,
  and the bridge a copy of the temperature's; each formula has one body now, in `src/error.cyr`.
- **What it costs:** a temperature takes 1.3 µs at 5,778 K and 1.7 µs at 10,000 K, from 0.15 and 0.44 µs. A wavelength
  takes what it did (57 ns at 550 nm, from 67), except below 420 nm: 108 ns, from 78. (Old and new body in one binary,
  alternating, the least of 20 runs on a busy x86_64 host.)

### Fixed — found at the move to cyrius 6.7.24
- **`pbr_split_sum_scale_bias` of a NaN n·v is NaN again.** cyrius 6.7.21 made `f64_min` pass over a NaN operand, and
  2.15.3 built with it answers an ordinary scale and bias. prakash's other calls of `f64_min` and
  `f64_max` were read for the same fault: none has it.
- **JSON integers from 2⁶³ to 2⁶⁴ − 1 decode.** bayan 1.11.2 (cyrius 6.7.19) reads an integer past i64, where it refused
  the document before, but tags this range apart, and the decoders took the tag for a wrong type.

### Fixed — statements that were not true
- **The Rayleigh functions leave out the King factor, and now say so**: coefficient, depth, transmittance and sky colours.
  The comment at the prefactor gave the depth's residuals against Hansen & Travis as −3.1%, +0.3% and +1.8% at 400, 550
  and 700 nm; those of the depth as it is are −7.5%, −4.3% and −2.8%, and with the factor −2.9%, +0.4% and +1.9%. No value moved.
- **`br_visibility_to_extinction`** is Koschmieder at a contrast of 2% and gives the total extinction, not the Mie part.
  The comment says what to subtract, and to pass 1.306 times a meteorological optical range, which is defined at 5%.
- **`br_density_to_rayleigh_scale`** is for the scattering coefficient, not for an optical depth, which goes with the pressure.
- The header of `atmosphere.cyr` still named the constants that 2.4.5 replaced. Bodhaine's King factor at 550 nm is
  1.04882, not the 1.0478 of a test's comment.
- `docs/architecture/overview.md`, the README and the upgrade guide had tanmatra and soorat on the Rust crate and ranga
  at 2.2.8. All three are on Cyrius at 2.15.2, and tara at 2.15.3. The overview and a comment in `src/serialize.cyr`
  also said that bayan's decoder mis-rounds; it has been correctly rounded since bayan 1.5.7.
- **`docs/guides/upgrading.md` had no word on 2.15.3**, which moved three table cells and so every colour on the 1931
  observer. It has a section now, one for 2.6.0 to 2.10.0, and a table of every name the core bundle gained since
  2.5.1, the private ones too: a second definition of a name is only a warning in Cyrius, and the last one wins. 2.16.0
  adds six private names outside the `_prk_` prefix.
- **`docs/guides/allocation.md`:** what a JSON encoder allocates depends on the consumer's stdlib, and the figures were
  those of a stdlib before cyrius 6.7.21. From there a D65 spectrum takes 1,688 bytes where it took 2,576, and an `Rgb` of
  short decimals 144 where it took 136. The guide has both now. It also called `alloc_reset()` the only way to get memory
  back in a running process. From cyrius 6.7.19 `alloc_push` holds a step's allocations in an arena; the guide has the
  recipe and `tests/hardening.tcyr` runs it.

### Changed
- **cyrius 6.7.24.** The stdlib brings ganita 1.2.15 → 1.5.1 and bayan 1.11.1 → 1.11.7. The table of transcendental edge
  cases in `src/error.cyr` was measured again and every row stands. Three pinned behaviours of the toolchain moved, and
  their pins with them:
  - `f64v_scale` no longer writes past an odd count (cyrius 6.7.19). `pattern2d_normalized` still hands it an even one,
    for consumers on an older compiler;
  - a JSON document with a number past the double range is `PK_ERR_PARSE` (bayan 1.11.2), as are a raw control byte in a
    string and a string that is not UTF-8, which decoded before. `-0` decodes to −0.0;
  - the NaN of a negative base's fractional power has its sign bit clear (ganita 1.3.1), as it always had on aarch64.

  `f64_min`'s NaN, above, apart, no other optics result was seen to move on x86_64: 380,000 floating-point results of 568
  functions, recorded while 2.15.3's test suites ran under 6.7.18 and under 6.7.24, differ in that one sign bit. On aarch64
  `f64_exp` moves by 1 ulp in one result of ten (cyrius 6.7.21), and `planck_radiance` with it.
- **Speed.** Of the 195 benchmarks that 2.15.3 has too, 194 take less time than 2.15.3 built with 6.7.18: the median row
  0.62 of it, the three JSON encoders a quarter. The other is `bridge/stellar_temperature_to_rgb`, 0.18 → 1.3 µs, for the
  correct rounding above. (Each row's least of four alternating runs on a busy x86_64 host.)
- **hisab 3.6.0** (test scope, and the fft bundle's consumers). It needs cyrius 6.7.23; on an older toolchain a consumer of the
  fft bundle keeps 3.4.1. It takes sakshi as a stdlib leaf, so prakash's own `cyrius deps` no longer prints
  `refusing to overwrite stdlib leaf 'sakshi'`. ⚠ **Its `num_fft` moves the last digits of a diffraction pattern or PSF with a
  side of 2,048 or more**: 277,578 of the 4,194,304 cells of `diffraction_pattern_circular(2048, 300)`, by at most 1.8 × 10⁻¹¹
  under a peak of 8.0 × 10¹⁰. The sizes tried up to 1,024 keep their bits, and so does every size tried with hisab 3.4.1.
- `pattern2d_normalized`'s and the roadmap's notes on `memcpy`, the f64v calls, the cost of the transcendentals and JSON
  strings are measured at 6.7.24.
- The two workflows download the cyrius installer to a file, with retries, and then run it, where they piped it into `sh`.
- The LICENSE notice now says version 3 only, as the manifest always did.

## [2.15.3] - 2026-12-18 — three cells of the standard tables

Found by tara's optics bridge, which compared the CIE 1931 table with the CIE's own data file before standing on it.
Every standard table prakash carries was then compared the same way, 22 of them. Toolchain unchanged, cyrius 6.7.18.

Suite **14,647 → 14,653 assertions across 42 suites**, 0 failed. `deps --verify` 114/114; `#must_use` 587, 0 lost.

### Fixed — three cells are now the CIE's
- **`cie_1931_table`, x̄ at 485 nm: 0.05801 → 0.05795** (the CIE has 0.05795001). Every colour on the 1931 observer
  moves a little: the chromaticity x of a 5,772 K black body by 6 × 10⁻⁷.
- **`illuminant_d65` at 640 nm: 83.69 → 83.70** (83.6992).
- **`illuminant_d50` at 540 nm: 100.75 → 100.76** (100.755).
- No test could see them: the sums, the landmark values and the colour temperatures pass with either value. Every cell
  of the three tables is pinned by a digest now, and these three by value.

### Checked — the other nineteen tables hold
- CIE 1964, CIE 2015 at 2° and 10°, V(λ), V′(λ), S₀ to S₂, F2, F11 and the eight test colours: each cell is the CIE's
  published value, or that value rounded. The CIE 2015 tables have no row below 390 nm to compare with.

## [2.15.2] - 2026-11-08 — consumer-clean bundles, nonlinear optics, negative-index media, the CIE 2006 observer

Two pieces of work in one release, as asked:
- the repair of `docs/development/issues/archived/2026-11-08-bundle-consumer-compile-warnings.md`,
  filed by tanmatra's port: a consumer of `dist/prakash.cyr` could not compile warning-free;
- the three items the roadmap had pinned to 2.16.0, 2.17.0 and 2.18.0: nonlinear optics,
  negative-index media and the CIE 2006 physiological observer. The roadmap now pins nothing.

Toolchain unchanged, cyrius 6.7.18. **One breaking change:** the four 2D-FFT entry points moved
to a third bundle (below; `docs/guides/upgrading.md` has the migration).

Suite **14,191 → 14,647 assertions across 42 suites** (three new), 0 failed. `cyrius audit` exits 0
with its bench section passing; `deps --verify` 114/114; `#must_use` 551 → **587**, 0 lost, and equal to the raw count; reference coverage
**586/586**. Benchmarks 185 → **195**. `scripts/check-consumer-link.sh` passes in both its
modes: the pinned toolchain bare, and cyrius 6.6.13's stdlib.

### Breaking — the FFT surface has its own bundle
- **`diffraction_pattern_2d`, `diffraction_pattern_circular`, `psf_from_wavefront` and
  `psf_diffraction_limited` moved to `src/wave_pattern_fft.cyr`.** That module ships only in the
  new `[lib.fft]` profile, `dist/prakash-fft.cyr`: the core plus the FFT surface. A consumer of it
  declares `[deps.hisab]` itself.
  - These were prakash's only calls into hisab. Nothing else in prakash calls them, so the split
    moved code and changed no value.
  - The rest of `wave_pattern` stays in every bundle: `Pattern2D`, the point sources,
    `interference_pattern`, `spectrum_strip*`.
- **The ai bundle no longer carries them either.** It is the core plus the AI client. No bundle
  combines the AI client and the FFT surface.
- An add-on bundle of `wave_pattern_fft` alone was tried. It fails distlib's compile-verify,
  which needs `error.cyr`'s `PK_ERR_*` in the same unit, so the fft bundle is whole, like ai.

### Fixed — a consumer of the bundle compiles warning-free
The issue named three diagnostics that every hisab-free consumer saw and could not silence
without editing its vendored copy. Its repro now reports 0 of them.
- **Two `comparison mixes f64 and integer operands` in the CRI fast path**
  (`_cri_tcs_xyz`, `dist/prakash.cyr:9213-9214`).
  - The alignment test compared untyped `Spd_*` getters with `f64_from(380)` and `f64_from(5)`.
    It now compares them with the bit patterns `0x4077C00000000000` and `0x4014000000000000`:
    the same bit compare, and silent.
  - `tests/constants.tcyr` pins both literals.
  - `tests/spectral_cie.tcyr` pins that the test is still exact. An SPD one ulp off in its start
    (either way) or its step takes the interpolating path, and each case is built so the two
    paths give different X. Two mutants that make either compare tolerant are killed.
- **`undefined function 'num_fft'`.** The core and ai bundles no longer contain the FFT surface
  (above), and no code line in them names `num_fft`.
- **`refusing to overwrite stdlib leaf 'sakshi'`, on prakash's account.** First, confirmed: the
  stdlib snapshot that wins is byte-identical to hisab's sakshi package (2.5.10,
  sha256 `8a819554…`).
  - `[deps.hisab]` is now `scope = "test"`. It is a dependency of prakash's suite and of the fft
    bundle's consumers, not of prakash, and cyrius never walks a dependency's test-scope deps.
  - A consumer of prakash therefore no longer resolves hisab: not its 3.6 MB, which nothing
    included, and not its sakshi package, which caused the warning.
  - ⚠ prakash's own resolve still prints it. Its test pass resolves hisab, and the `sandhi` leaf
    requires the `sakshi` leaf, so dropping `sakshi` from `[deps] stdlib` changes nothing
    (measured). Only hisab can retire it, by taking sakshi as a stdlib leaf.

### Changed — dependencies, bundles and their gates
- **`include "dist/prakash.cyr"` now compiles on its own at the pin.** With hisab out of
  distlib's verify, each bundle's `# Requires` block is the true leaf set (nine for the core,
  instead of bayan alone).
- **`scripts/sync-deps-sidecar.sh` stays, for a new reason, and writes three sidecars.** The
  published `dist/*.deps` are still the declared lists, not the generated nine. The generated
  set is the pinned snapshot's include closure: at 6.7.18 bayan pulls in syscalls, io and result,
  and at 6.6.13 (the README's floor) it does not, so the nine are refused there on `SYS_WRITE`
  and the `file_*`, `Ok` and `Err` calls. Its header records the measurement.
- **`scripts/check-consumer-link.sh` rewritten for three bundles.** It now asserts:
  - the core compiles with no undefined function and no warning at all;
  - it runs with ranga's values;
  - it compiles alone at the pin;
  - it does not ship the FFT surface;
  - the fft bundle refuses an FFT call without hisab, for `num_fft` only;
  - with hisab, in either include order, the fft bundle builds and gives an Airy pattern peaked
    at the centre.
- **CI** runs `cyrius distlib --all` and fails on an untracked dist file as well as a changed one.
  It scans the fft bundle for TLS symbols too. The release workflow ships `prakash-<v>-fft.cyr`.
- `tests/ai_bundle.tcyr` checks an interference grid through the ai bundle in place of the PSF it
  no longer ships.

### Added — nonlinear optics (`wave_nonlinear`, new module; the roadmap's 2.16.0)
- **Second-harmonic generation:**
  - `shg_phase_mismatch` gives Δk = 4π(n₂ω − n_ω)/λ.
  - `shg_coherence_length` gives π/|Δk|, Fejer's definition (Boyd's 2/Δk and the 2π/Δk of some
    texts are named in the header), and +∞ at phase matching.
  - `shg_qpm_period` gives 2 l_c.
  - `shg_qpm_d_eff(d, m, D)` gives (2/(mπ)) sin(mπD) d, exactly 0 for even orders at 50% duty.
  - `shg_phase_matching_factor` gives sinc²(ΔkL/2).
  - `shg_efficiency` is the plane-wave, undepleted-pump η = 8π²d²L²I sinc²/(ε₀c n_ω² n₂ω λ²). It
    takes Δk as given, so a QPM grating or a tuning offset rides in it.
- **The Kerr effect:**
  - `kerr_index` gives n₀ + n₂I, and `kerr_n2_from_chi3` gives 3χ⁽³⁾/(4n₀²ε₀c).
  - `kerr_phase` gives (2π/λ)n₂IL.
  - `kerr_b_integral` sums that over a path of elements.
  - `kerr_spm_frequency_shift` gives −(2π/λ)n₂L dI/dt; the leading edge red-shifts for n₂ > 0.
  - `kerr_spm_max_frequency_shift` gives √2e^(−1/2) φ_max/T₀ for a Gaussian pulse (Agrawal's 0.86).
  - `kerr_critical_power` is the Townes power N_c λ²/(8π²n₀n₂), N_c = 11.70089652.
  - `kerr_critical_power_gaussian` gives Fibich & Gaeta's 1.8962 λ²/(4πn₀n₂).
- **Pinned against references that share no formula with the code:**
  - the efficiency through Boyd's Gaussian-units form, with d, I, L and λ converted;
  - |∫e^(iΔkz)dz|² by Simpson's rule;
  - a periodically poled crystal summed in closed form segment by segment. It equals a
    phase-matched crystal with d_eff = 2d/π, which pins the coherence length, the QPM period
    and Fejer's factor together;
  - n₂ through Boyd's esu form;
  - N_c shot in the suite from ΔR − R + R³ = 0 (R(0) = 2.2062009, Weinstein).

### Added — negative-index media (`wave_nim`, new module; the roadmap's 2.17.0)
- **Index and impedance:** `nim_index` gives n = √ε√μ with principal roots, so Im n ≥ 0 and
  Re n < 0 exactly where arg ε + arg μ > π. `nim_impedance` gives z = √μ/√ε with Re z ≥ 0.
  `nim_index_real` covers lossless real media and gives NaN for a single-negative one.
- **Responses:** `nim_drude`, `nim_lorentz`, and Pendry's split-ring `nim_srr_permeability`
  1 − Fω²/(ω² − ω₀² + iγω).
- **Refraction:** `nim_snell` uses signed indices, so the ray refracts negatively.
  `nim_fresnel` runs from a lossless double-positive or double-negative medium into a passive
  complex (ε, μ). It writes s and p amplitudes in ray_fresnel's Chipman sign, and the energies.
- **The flat lens:**
  - `nim_slab` gives a slab's t and r at any kx, evanescent included.
  - `pendry_lens_transfer` gives the image transfer T = t e^(iq₁k₀d): exactly 1 for ε = μ = −1 at
    every kx, even where t itself overflows.
  - `pendry_resolution_limit` is Smith et al.'s ln(2/δ)/d.
  - `veselago_image_distance` gives d/|n| − a, and `veselago_internal_focus` gives a|n|.
- **Pinned against:**
  - Kramers-Kronig, Re χ rebuilt from Im χ alone, for all three responses (it pins the time
    convention to causality), and the f-sum rule;
  - `fresnel_amplitudes` (itself pinned by a 6×6 Maxwell solve) from vacuum and from glass,
    through TIR;
  - `multilayer_rta` for μ = 1 slabs;
  - a 4×4 boundary-value solve written in the suite;
  - the 80-digit Airy form for the lossy lens;
  - rays traced with `nim_snell` alone;
  - duality, R + T = 1, the matched r = 0, and tangential-E continuity into and out of a
    double-negative medium.

### Added — the CIE 2006 physiological observer (`spectral_cie2006`, new module; the roadmap's 2.18.0)
- **The model:** `cie2006_new(field, age)` builds an observer for a field of 1–10° and an age of
  20–80. Its cone fundamentals come from CIE 170-1:2006:
  - photopigment low-density absorbances, self-screened by peak densities 0.38 + 0.54e^(−f/1.333)
    and 0.30 + 0.45e^(−f/1.333);
  - the macular pigment, 0.485e^(−f/6.132);
  - the lens and ocular media with the age model (1 + 0.02(A − 32)), (1.56 + 0.0667(A − 60))
    from 60;
  - densities rounded half away from zero to 3 decimals, as the CIE TC 1-97 reference calculator
    does.
- **Lookups:** `cie2006_lms` gives the energy or quantal fundamentals at any wavelength in
  390–830 nm, linear between whole nanometres, with S exactly 0 past 615 nm.
  `cie2006_ocular_density`, `cie2006_macular_density` and the three `*_peak_density` functions
  expose the filters.
- **The two standard observers.** At exactly 2° and 10°, age 32, the energy fundamentals are the
  published tables (nine figures at every whole nanometre, 2,216 values), as the calculator returns
  them. The published tables are interpolated from 5-nm values, while the model's inputs carry
  kinks where the macular density reaches 0 (550 nm) and the ocular density does (660 nm). So the
  model departs from the 2° table by up to 2.8e-4 between the 5-nm rows (551–554 nm), though within
  1.5e-6 on them. Any other field or age, 2 + 1 ulp included, is the model.
- **CIE 2015 XYZ:** `cie2006_lms_to_xyz` and `cie2006_xyz_cmf` give the CIE 170-2:2015 XYZ
  functions for 2° and 10° (an f64 field of exactly 2.0 or 10.0, as `cie2006_new` takes). Built on
  the published fundamentals, they reproduce the published 1-nm XYZ tables to their seven figures.
  - The x̄ and z̄ coefficients were verified here by a least-squares fit to the published tables.
  - The ȳ coefficients are the calculator's own.
  - Other fields have no published transformation, so they are refused.
- **The data:** the calculator's own inputs, read at every whole nanometre (1,703 values).
  - `D_ocul,2` follows the calculator's cubic spline, ringing past 460 nm included, because an age
    other than 32 weighs it.
  - Each fundamental is normalized to the maximum of the cubic through the 1-nm samples about its
    peak. Measured over fields 1–10° in steps of 0.25 and ages 20–80 in steps of 2, that is within
    6.4e-6 (L), 3.4e-5 (S) and, for M, 4.5e-6 in quanta but 8.0e-5 in energy, of the calculator's
    0.1-nm peak. The M worst case (6.75°, 80) is a second energy peak at 553.4 nm, narrower than
    1 nm, which no interpolation of 1-nm inputs can find.
- **Pinned against the published tables:**
  - the standard observers exactly, at 172 rows of the 1-nm tables (551–554 and 655–668 nm
    included), and their XYZ to the published 1-nm tables' seven figures;
  - the coefficients of both matrices exactly, by unit vectors;
  - the MODEL at 2° (field 2 + 1 ulp) within 1.5e-6 on the table's 5-nm rows, and at 10° within
    1e-5: that table is Stockman & Sharpe's own, and the model reproduces its shape only to 6.9e-6;
  - equal x̄, ȳ, z̄ integrals;
  - six other observers, the M worst case among them, on 63 rows off the 5-nm knots, and the ocular
    density where the reference's spline rings. All against the model evaluated outside this code
    (numpy, the calculator's 0.1-nm data); the review's independent replica agrees with those
    references to 4.4e-16.

### Verification
Each new module had an independent review against the literature, with a mutation sweep:
- **Nonlinear: one physics defect.** The Gaussian-beam critical power was Marburger's
  3.77λ²/(8πn₀n₂), credited to Fibich & Gaeta. Their value is 1.8962λ²/(4πn₀n₂), 0.6% higher and
  1.8% above Townes. Also fixed:
  - a −0 efficiency;
  - NaN past |ΔkL/2| = 2⁶³ (the factor is below 1.2e-38 there, now 0);
  - 0·∞ = NaN in a Kerr phase whose I·L overflows;
  - three constants 1 ulp off;
  - eight surviving mutants, each now killed by a new assertion.
- **Negative-index: one high-severity defect.** The lossless perfect lens gave T = −8.6e-8 at
  kx = 22.63, k₀d = 2, reported as success; one random kx in 27 failed. q₁ and q₂ round
  differently, so Y₁ + Y₂ came out at an ulp instead of 0.
  - The suite had sampled only kx = k/4, where both are exact.
  - The slab is now t = 1/[e^(iφ) − (i/2)(S²/Y₁)m k₀d sinc φ], with S built from
    μ²(Y₁² − Y₂²) = μ(μ − ε) − kx²(μ − 1)(μ + 1), which is exactly 0 at the lens.
  - That also fixed wrong values reported as success where e² went subnormal (κk₀d > 354), the
    sign of Im T for a lens with δ = 1e-9, and near-zero-ε slabs (t = 2i at ε = 1e-36, now
    0.8 + 0.4i).
  - Also fixed: −0 outputs; the Drude, Lorentz and split-ring forms rescaled so no squared
    frequency under- or overflows; `nim_index_real` at 1e-200; eight survivors killed.
  - A mutant restoring the direct Y₁ + Y₂ is killed by five assertions.
- **CIE 2006: two over-claims.** Both came from tests that sampled only where the error is zero.
  The model and all 1,703 embedded values checked out bit-exact.
  - **The standard observers between 5-nm rows.** `cie2006_xyz_cmf(552, 2)` gave ȳ = 0.9932162,
    where the published table has 0.9934913: 2.8e-4 low. The suite had pinned only the 5-nm rows,
    where the error is at most 1.7e-6. The standard observers now return the published tables
    (above), pinned at 172 1-nm rows.
  - **The normalization bound.** It was stated as 9e-6 and 3e-5 from a coarse sweep; the
    measured bound is 8.0e-5 (M energy). Documented, and pinned at its worst case.
  - Also: S ramped from 615 to 616 nm instead of stopping at 615; the XYZ functions took an
    integer field where `cie2006_new` takes an f64; five survivors (two matrix digits, the
    interpolation weight in two places, the spline ringing) are killed now.

### Performance
New rows only, and no comparison is claimed for existing ones. The core bundle grows from 945 KB
to 1.19 MB, most of it the CIE 2006 data (3,919 values). The new rows, on a shared host:
- `nonlinear/shg_efficiency` 129 ns, `kerr_b_integral_3` 102 ns, `kerr_critical_power` 26 ns;
- `nim/index` 145 ns, `nim/fresnel` 498 ns, `nim/slab_evanescent` 728 ns,
  `nim/pendry_lossy_lens` 709 ns;
- `cie2006/new` 320 µs (six normalizations over 441 rows, paid once per observer);
- `cie2006/lms` 98 ns and `cie2006/xyz_cmf` 126 ns, both for the 2° standard observer, whose
  energy fundamentals are a table read. A model observer's lookup costs about 1 µs, measured
  before the standard tables went in.

## [2.15.1] - 2026-11-02 — a P(-1) audit of the whole library, and the documentation brought up to date

The first whole-library audit since 2.4.8. Ten modules or major features have landed since then
(`wave_beam`, the aberrated OTF, `ray_grin`, `wave_doe`, absorbing multilayers and fiber
dispersion, `ray_prt`, `wave_focus`, `lens_aberration`, `spectral_fluor`), each reviewed only as
it shipped.

The method:
- mechanical sweeps across all 33 modules for the classes earlier audits found by hand: unchecked
  allocations, handles and buffers dereferenced before a null check, per-call scratch that a bump
  allocator never frees, and pure functions without `#must_use`;
- four independent reviews in parallel, by module group, each judging the code against the
  literature rather than its own comments. `wave_focus`, `lens_aberration` and
  `spectral_fluor` had each been reviewed as they shipped in the last three releases, and are
  out of this pass's scope;
- every finding reproduced before it was repaired, and given a test that fails on the old code.

No API is removed or renamed. Toolchain unchanged, cyrius 6.7.18.

Suite **13,681 → 14,191 assertions across 39 suites**, 0 failed. Every new group was run against
the 2.15.0 code and fails there, except the R_p/R_s pin, which was right and simply never read.
`cyrius audit` exits 0 with its bench section passing; `deps --verify` 114/114; `#must_use`
540 → **551**, 0 lost; reference coverage **550/550**. Benchmarks 184 → **185**. Both consumer-link
checks pass: the pinned toolchain bare, and cyrius 6.6.13's stdlib.

### Fixed
- **Fourteen functions wrote through a null output pointer or read a null input buffer**
  (SIGSEGV). This is the class 2.2.8 repaired for `multilayer_rt` and `pbr_integrate_brdf_lut`,
  and 2.7.0 for the OTF entry points; nothing had swept for the rest. They now refuse, writing
  nothing:
  - outputs: `atm_sky_color_rgb`, `atm_sunlight_color`, `atm_sunset_gradient`,
    `br_stellar_temperature_to_rgb`, `lens_depth_of_field`, `lens_petzval_radius`,
    `pbr_iridescence_rgb`, `pbr_sample_ggx`, `pbr_sample_cosine_hemisphere`,
    `pbr_split_sum_scale_bias`, `fresnel_integral_cs`, `zernike_noll_to_nm`;
  - input buffers: `fraunhofer_1d` and `huygens_fresnel_1d`, NaN for a null aperture with
    pairs > 0.

  Each returned 0 before and still returns 0 (`PK_ERR_NONE`) on success, so no caller's success
  check moves. A null now gives `PK_ERR_INVALID_PARAMETER`. `lens_petzval_radius` keeps 1 for
  a curved field and 0 for a flat one.
- **`zernike_noll_to_nm` answered indices that do not exist.** Noll indices start at 1:
  - j = 0 returned piston's (0, 0) as success;
  - a negative j returned garbage as success;
  - a j near 2⁶³ looped for minutes on its way to an overflow.

  It now refuses j outside [1, 2³¹ − 1].
- **The colour rendering index kept 392 bytes of internal scratch per call** on an allocator
  that never frees: the 88-byte context and four 16-byte (u, v), (c, d) pairs. They are stack
  locals now. One Ra costs 1528 → 1136 bytes and one R_i 968 → 800, with the values unchanged
  to the bit. The rest is the reference spectrum and the XYZ results the public API returns.
- **`cri_special` and `color_rendering_index` returned 0.0 for an internal failure**, a
  legitimate score. The 2.2.8 note above `cri_special` promised NaN, and they now return it.
- **A null handle answered 0.0 from 41 f64 functions, a value each of them also computes.**
  CLAUDE.md asks that a null handle be distinguishable from a computed zero. For these functions
  without an `err_out` it was not:
  - `color_rendering_index(null)` read like a source with Ra = 0;
  - `sellmeier_n_at(null, λ)` like an index of 0;
  - `spd_at(null, λ)` like an SPD with no power at λ.

  Nine of them had their 0.0 pinned as "the documented, tested contract", so this changes a
  contract on purpose. They answer NaN now, and so do three related non-answers:
  - an index outside the object in `mueller_get`, `pattern2d_get` and `cri_special`;
  - `spot_rms_radius` of no spots, which said 0, a perfect focus;
  - `lens_mtf_polychromatic` with no weight.

  `luminous_flux`, `luminous_efficacy` and `luminous_flux_scotopic` also answer NaN if their
  internal V(λ) table cannot be allocated. The full list is in `docs/guides/upgrading.md`.
  Physically real zeros are unchanged and pinned beside them: `spd_at` outside its range, a
  wavefront outside its pupil, the DOP of unpolarized light. `tests/hardening.tcyr` checks all
  45 null, empty and out-of-range calls in one group, and 38 existing assertions that pinned 0.0
  are re-pinned to NaN; on the 2.15.0 code those 38 fail.
- **wave_core, wave_polarization, wave_airy, wave_fabry_perot — five wrong results:**
  - `thin_film_reflectance` added the reflection's π to the phase and then halved it with the
    rest, returning cos²(2πnd/λ), which is 1 − R. A vanishing film read 1, its brightest. It is
    sin²(2πnd/λ) (Hecht 9.4.1).
  - `polarization_through_polarizer` applied Malus to atan2(e_y, e_x) and ignored the phase.
    Circular light passed whole at any angle, and linear light at −45° passed whole through a
    polarizer at +45°. It is the Jones projection now. The Jones phase convention is documented.
  - `biref_mica` used n_α = 1.5601 and n_β = 1.5936, a pair a cleaved sheet never sees, so Δn was
    0.0335. Every mica retardation was 8.2× too large. It is n_β = 1.5936, n_γ = 1.5977: Δn 0.0041,
    and a 589 nm quarter wave of 35.9 µm.
  - `stokes_degree_of_polarization` and `stokes_ellipticity_angle` compared with an absolute
    1e-15, so a fully polarized vector of intensity 1e-16 had DOP 0. Both are ratios and now
    test for exact zero.
  - `airy_first_zero` used 1.2196705, 5e-7 from j₁,₁/π = 1.2196698913 (A&S Table 9.5).
  - Fabry-Pérot took any reflectance: R = −0.5 gave T = 9 at a half order. The coefficient,
    finesse, transmittance and resolving power are NaN unless R is in [0, 1).
  - `grating_maxima` ran every order to `max_order`, hours for 2⁴⁰. It now stops at the first
    order that does not propagate, and checks its `vec`.
- **wave_diffraction:**
  - **The Fresnel integrals were the A&S 7.3.32 fit, good to 2e-3 at best.** Against a
    120-digit reference they were 2.2e-3 off (S at 2.08) and 6.2e-3 relative (C at 1.81). They
    jumped 1.6e-3 at the x = 1 seam between a three-term series and the fit, so C was
    discontinuous at its own first maximum. From x = 1e10 they returned NaN. They are now
    Moshier's Cephes rational fits, with the phase reduced from an exact x²: 2.6e-16 absolute and
    5.0e-16 relative at 4786 points over [0, 40), and finite at every x. The suite pins them at
    every eighth to x = 12, at both seams and out to 1e15.
  - `multilayer_rt` took |θ| ≥ π/2. Past grazing the incident admittance went negative and
    R_s > 1, T_s < 0 came back as a result. It refuses those angles and NaN, as `multilayer_rta`
    does.
  - A `multilayer_rt` layer at exactly its critical angle has cos θ = 0. s evaluated 0/0 = NaN
    and p reduced the layer to the identity. Both now use the analytic limit matrices, and agree
    with `multilayer_rta` to 1e-13.
- **Ray tracing:**
  - **`trace_recursive` sent every crossing into the surface's n_after,** whichever way the ray
    travelled. A ray reflected inside a glass slab crossed the front face glass-to-glass
    (R = 0) and escaped at n = 1.5, so the slab's multiple-reflection series stopped after one
    term: T = 0.9216, R = 0.0784. A crossing toward −z now enters the medium in front of the
    surface, and the series sums to Born & Wolf's 12/13 and 1/13. The off-axis biconvex tree the
    suite pinned at 8 segments and 3 interactions was itself wrong. It is 11 and 4. A null
    config SIGSEGVed.
  - `ray_fan_sagittal` tilted the field into x-z as well as spreading the rays in x, so it was
    the meridional fan turned 90°. Its field is now in y, shared with the meridional fan's
    chief ray.
  - `find_system_properties` returned reduced distances:
    - `bfd` was 1/φ for a single surface into glass, where a traced ray crosses the axis at
      n′/φ (20 against 30);
    - `ffd` never saw the object medium;
    - `entrance_pupil` was a hard-coded 0, and `exit_pupil` was bfd − efl, the rear principal
      plane.

    Now: BFD = −n′y/(n′u′), FFD = n times the reverse trace's, and NaN for both pupils, since a
    prescription has no stop. A radius of 0 or NaN is refused. Pinned against Hecht's thick-lens
    formulas from water through glass into n′ = 1.2.
  - `prescription_doublet` with v₁ = v₂ built a lens of infinite radii. It is refused.
  - `optical_path_length` dropped the last leg without a word when the image plane lay behind the
    final ray. It is subtracted now, the sign the OPD functions use. A ray parallel to the plane
    is refused.
  - Back-side incidence (d·n > 0) is refused by `ray_refract_3d`, `ray_snell_3d` and
    `fresnel_unpolarized` (past 90°) with `PK_ERR_INVALID_ANGLE`. `ray_snell_3d` had returned
    R = 25.
  - At the angle `ray_critical_angle` returns, about one n₁ in three rounded to sin θ_t = 1 + 1 ulp,
    and `ray_snell` and `fresnel_unpolarized` reported TIR at the angle that defines its onset.
    A sine at most 4 ulps above 1 is now grazing; 1e-9 rad beyond is still TIR.
  - Indices that are ≤ 0, NaN or infinite are refused:
    - by `ray_snell`, `ray_critical_angle` (n₂ = 0 gave 0, n₂ = −1 gave −0.73 rad) and
      `fresnel_unpolarized` (NaN with no error);
    - by `fiber_na`: (−1.5, −1.4) gave NA = 0.54;
    - by `medium_custom`, which took NaN and ∞.
  - `sellmeier_n_at` clamped n² < 1 to 1.0, so just below a pole, where n² = −5e6, it answered
    vacuum. It also dropped a term at its pole, read λ = 0 and NaN as 1.0, and a negative λ as
    n(|λ|). It is now NaN for a wavelength that is not finite and > 0, at a pole, and where
    n² < 0. Between 0 and 1 it returns the model's own value. `schott_n_at`, `cauchy_n_at` and
    `conrady_n_at` share the wavelength domain, and `prism_dispersion` reports
    `PK_ERR_WAVELENGTH_RANGE`.
  - `trace_sequential_polarized`, `prism_angular_spread` and `lens_cardinal_points` returned 0
    without an error code when an allocation failed. They now write `PK_ERR_ALLOCATION`.
  - Pins tightened where the old ones could not fail. `R_p/R_s` had never been read; it is pinned
    at 45° and at Brewster. Others went:
    - MFD, ±2 µm → 1e-17 m;
    - mismatched coupling, a range → 16/25;
    - gold's reflectance, 0.82 ± 0.05 → 0.787563.
- **Zernike, patterns, beams:**
  - **`zernike_radial` summed the explicit series with i64 factorials.** (n − s)! passes 2⁶³ at
    n = 21, so from there every value was garbage: R₂₂⁰(1) = −1.2e3. Below that, the
    alternating terms cost R₂₀⁰ six digits near ρ = 1. It is the Jacobi-polynomial recurrence now.
    It is within 1.4e-15 of exact rational arithmetic at 84 points through n = 60, and
    Rₙᵐ(1) = 1 exactly through n = 200.
  - `zernike_nm_to_noll` mapped pairs that are not Zernikes onto real indices: (2, 1) onto
    astigmatism and (1, 0) onto tilt. They return 0. Noll's table is pinned through j = 28,
    and the round trip through j = 5000.
  - `zernike_wf_evaluate` dropped coefficients below 1e-15, which in metres is a wavefront of
    1e-15 m. It counts every nonzero one now.
  - `zernike_wf_to_grid(wf, 1)` evaluated at 0/0 and left the cell 0. It is the pupil centre.
  - `zernike_wf_peak_to_valley` of no samples was 0, a perfect wavefront. It is NaN.
  - `zernike_wf_strehl_ratio`, `interference_pattern` and `psf_from_wavefront` took λ ≤ 0 or
    NaN. `diffraction_pattern_circular` took a NaN or negative radius. All are refused.
  - `point_source_new` had no length header, so `point_source_set` read the heap word before it as
    a length and wrote past the 32-byte source, as success. It is a one-element array now.
  - `spectrum_strip_range` painted NaN red, and both strip functions leaked a 24-byte scratch
    per call.
  - **wave_beam:** `beam_m2`, `beam_parameter_product`, `oam_flux` and
    `spiral_phase_plate_step` overflowed to +∞ from finite inputs and returned it with
    `PK_ERR_NONE`. `gaussian_divergence` underflowed to 0 the same way. All are refused now.
    `beam_second_moment_radius` squared offsets in metres, so dx = 1e200 gave W = ∞. It forms
    its moments in sample units.
  - The pins that were too weak to fail are pinned against textbook polynomials and Noll's
    table: the named-aberration constructors, interior radial values, and Noll indices past
    j = 11. The PSF is pinned by exact identities: centre = N², Parseval's total = n²N.
- **lens:**
  - **`lens_mtf_through_focus` multiplied the in-focus MTF by |sinc(πW₀₂₀v)|,** which is not the
    defocused OTF at any defocus. At f/2.8, 550 nm and 200 c/mm it read 0.606 at Δz = 10 µm,
    where the pupil gives 0.452, and 0.582 at 20 µm, where it gives 0.132. It could never show
    the contrast reversal past the first zero. It is now the defocused pupil's autocorrelation
    (`lens_mtf_seidel` with W₀₂₀ = Δz/(8N²)). It matches a separate one-dimensional
    quadrature to 1e-12 at 15 points, including the reversal at 40 µm.
  - `lens_lensmaker_focal_length`, `lens_thick_focal_length` and `lens_cardinal_points` took
    R = 0, and 1/0 made f = 0 as success. They refuse 0 and NaN. An infinite radius is still a
    plane.
  - `lens_mtf_diffraction_limited` read every negative frequency as 1. The MTF is even.
- **pbr:**
  - **`pbr_iridescence_fresnel` lost the sign of the amplitude product and modelled s only.**
    A soap film has r₀₁ = −r₁₂, so a vanishing film read 0.077 (the quarter-wave maximum) and a
    quarter-wave film read 0. It is now the Airy sum with signed amplitudes, s and p averaged,
    and 1 under total reflection. It agrees with a 50-digit characteristic-matrix computation
    to 6e-17 at ten films.
  - `pbr_sss_profile_burley` returned 1/(2πd²) below r = 1e-15 and called it the limit. There
    is none: it went from 0.159 at r = 1e-16 to 4.1e13 at 1e-15. It is +∞ at r = 0, and NaN for
    d ≤ 0 (d < 0 gave a negative profile).
  - `pbr_subsurface_diffuse` used F_ss90 = roughness², which is not Burley's (l·h)²·roughness
    at any l·h, and returned 2.5e13 at grazing. It is Burley at l·h = 1, and 0 for n·l or
    n·v ≤ 0, as Disney's code is.
  - GGX (isotropic and anisotropic) clamped a back-facing half vector to n·h = 0 and answered
    α²/π. It is 0, χ⁺(n·h).
  - `pbr_henyey_greenstein` returned −0.021 for g = 2, and 0 at the forward peak of any g
    within ~1e-8 of 1, where the true value is up to ~1e15. It is NaN unless |g| < 1, and the
    floor is gone.
  - `pbr_ior_to_f0(−1)` gave +∞ and `pbr_sss_transmittance` with negative extinction gave
    2.72. Both are NaN.
  - `pbr_clearcoat_geometry` was documented as Kelemen. It is the G = 1 Cook-Torrance
    denominator, and now says so.
- **spectral:**
  - `planck_radiance` read λ = 0 as 0 and a negative λ as a negative radiance. Both are NaN now.
  - `color_rendering_index` scored an 800 K blackbody 82.9 against its own Planckian
    reference. The CCT search converges on its 1000 K edge, so the reference was wrong.
    CIE 13.3's own limit now applies: NaN when the source is more than DC = 5.4e-3 from the
    Planckian locus at its CCT. Every illuminant the library ships passes; the farthest is E,
    at 4.4e-3.
  - Per-call scratch the allocator never frees, now kept on the stack:
    - `xyz_to_srgb`: 48 bytes;
    - `rgb_to_u8`: 24 bytes;
    - `spd_to_srgb`: 96 bytes;
    - `spectral_band_similarity`: 784 bytes. It allocates nothing, and the reference SPD is a
      stack `Spd`.

    Each allocates its result only, and the values are bit-identical.
- **atmosphere, bridge:**
  - `atm_air_mass` read a NaN zenith as the horizon (37.92), and a negative angle as −z in the
    degree term (1.99948 at −60° against 1.99429). It takes |z| now, and gives NaN for NaN or ∞.
  - `br_spectral_class_to_temperature` answered G's 5500 K for every unknown letter, so G's own
    test could not fail. Unknown letters are NaN now.
  - `br_color_index_to_temperature` went negative past B − V = −0.674 (−9436 K at −1). It is NaN
    there.
- **serialize, ai:**
  - A number literal past the double range decoded as ±∞, as success. It is refused now; the
    only infinity on the wire is `null`.
  - An unbounded aperture encoded as `null` and was refused on the way back in. It decodes to +∞.
  - `lens_type_to_json` laundered `LENS_TYPE_INVALID` and every unknown code into "Diverging".
    It returns 0.
  - `spd_from_json` took a step ≤ 0.
  - A null name (`medium_custom`, `prescription_new`) or endpoint (`ai_*_config_new`) was taken
    at construction, and the encoder then read it off address 0. Both are refused now, at
    construction and in the encoders.
  - An endpoint or key holding a control byte is refused, which closes CR-LF request
    splitting through the URL.
  - A non-string `api_key` is refused. It used to be dropped without a word.

### Changed — documentation
- **Conventions written down:**
  - `wave_core`: the Jones phase convention;
  - `wave_doe`: its time convention, e^(−iωt), opposite to `wave_beam`'s e^(+iωt), so the two
    lens phases read with opposite signs;
  - `ray_prt`: "e^(−iωt) everywhere else in prakash" was false, since `wave_beam` is not.
- `docs/architecture/math.md` gains sections and corrects others:
  - new: Vectorial Focusing (2.13.0), photometry, CIE 13.3 CRI, the Zernike radial recurrence,
    the Jones polarizer and the through-focus OTF;
  - corrected: thin film, the Fresnel integrals, the Airy zero, Fabry-Pérot, Sellmeier, and
    the Burley, iridescence, clearcoat and Henyey-Greenstein entries.
- `docs/guides/upgrading.md` lists every value this release moves and every new refusal.
- `README.md`:
  - a paragraph on how errors are reported;
  - the tag and counts.
- `SECURITY.md` has a supported-versions table.
- `CONTRIBUTING.md`:
  - the `err_out` precondition and null refusals;
  - that correctness comes from the literature, not the Rust original, with the modules that
    were never ported;
  - same-binary or interleaved benchmarking;
  - `cyrius audit`'s exit code, which hides a bench that does not compile.
- `docs/architecture/overview.md` carries this release's per-module test counts.

### Performance
Measured two ways, both on a host whose load average sat near 35 from another session's run:
- the whole suite, 2.15.0 export against this tree, interleaved three rounds each: per-row medians
  give a median ratio of 0.995 and a geometric mean of 1.006, so no whole-suite movement. Single
  rows swing from −68% to +326% on code that did not change, so none is quoted from it;
- the functions whose cost changed on purpose, old and new copies in ONE binary, four rounds,
  medians. An A/A pair of the same function read 1028 against 707 ns, a 45% spread, so a smaller
  difference than that is not claimed.

What clears that spread:
- `zernike_radial` (8, 2): 520 → 110 ns (−79%). The Jacobi recurrence is cheaper than the
  factorial sum it replaced, as well as right.
- `fresnel_integral_c` at x = 2.3: 320 → 972 ns (about 3×, 2.2–3.2× across the A/A spread). This
  is the price of 3e-16 accuracy instead of 2e-3: two rational fits of degree 10, and an exact x²
  for the phase.
- `lens_mtf_through_focus`: 0.31 µs → 1.03 ms per defocus point. It now integrates the defocused
  pupil's autocorrelation on at least 64 × 64 nodes instead of evaluating a formula that was wrong.
  A new bench row, `lens/mtf_through_focus` (185 benchmarks), records it.

The scratch removed from `xyz_to_srgb`, `spd_to_srgb`, `rgb_to_u8` and `spectral_band_similarity`
is claimed in bytes, which `alloc_used` measures exactly: 48, 96, 24 and 784 per call. Their time
differences sit inside the A/A spread.

## [2.15.0] - 2026-11-02 — Fluorescence

Closes the 2.15.0 roadmap row and the gap `docs/research/physics-completeness-audit.md` §18
deferred: prakash had no luminescence. A fluorescent surface absorbs at one wavelength and
re-emits part of it at longer ones. Its response is then not one reflectance per wavelength but
a matrix from incident to emitted wavelength (Donaldson 1954). This builds that matrix and the
measurements behind it:
- excitation and emission spectra as `Spd`s, with their peaks and the Stokes shift;
- quantum yields;
- Förster transfer between two fluorophores.

New API only: nothing existing changes value or signature. Toolchain unchanged, cyrius 6.7.18.

Suite **13,460 → 13,681 assertions across 39 suites**, 0 failed; `cyrius audit` exits 0 with
its bench section passing; `deps --verify` 114/114; `#must_use` 520 → **540**, 0 lost; reference
coverage **550/550**. Benchmarks 180 → **184**.

### Added — fluorescence (`spectral_fluor`, new module)
- **Photons and energy:** `spd_energy_to_photons` and `spd_photons_to_energy` convert an `Spd`
  between W nm⁻¹ and photons s⁻¹ nm⁻¹ with the exact CODATA h and c. A spectrofluorometer's
  corrected spectrum counts photons, and Förster's overlap integral needs them.
- ⚠ **Two kinds of spectrum.** An emission spectrum is a DENSITY: per cm⁻¹ it is λ²/10⁷ times its
  value per nm, so it peaks elsewhere on that scale. An excitation or absorption spectrum
  (absorptance, ε, a corrected excitation scan) is a FUNCTION, a response per photon at λ. It
  has no per-nm unit, and it peaks at the same point on either scale.
- **`fluor_gaussian_band(center_nm, fwhm_cm1, start_nm, step_nm, n, kind, err_out)`** returns a
  band Gaussian in wavenumber, the shape electronic bands approach. `kind` sets which of the two
  it is:
  - `FLUOR_BAND_PROFILE`, an excitation or absorption band, 1 at its peak, which is
    `center_nm` on either scale;
  - `FLUOR_BAND_DENSITY`, an emission band with unit area per nm. Per nm it peaks BLUE of its
    centre and tails to the red: a 490 nm band 2500 cm⁻¹ wide peaks at 487.376 nm.
- **`fluor_peak_nm` and `fluor_peak_cm1`** find a spectrum's maximum as recorded per nm, or as a
  density per cm⁻¹ (for emission). They fit the parabola through the logarithms of the largest
  sample and its neighbours, against wavenumber.
  - Exact, to rounding, for a profile and for a density per cm⁻¹ Gaussian in energy.
  - A density per nm is within 4e-4 of a step, over centres of 250–1200 nm, widths of
    1000–6000 cm⁻¹ and steps of 0.5–10 nm.
  - NaN when the maximum is on the first or last sample, shared by two samples, or equal to a
    neighbour (a flat top, as a saturated detector gives).
  - The fit is local and smooths nothing: noise on the top three samples moves it.
- **`fluor_stokes_shift_nm`, `_cm1` and `_ev`** give the emission peak less the excitation peak.
  - nm: both per-nm peaks, as the spectra are recorded.
  - cm⁻¹ and eV: the excitation's peak as it stands, and the emission's per-cm⁻¹ peak.
  - Taken as photons, as a spectrofluorometer records it, the emission peaks per cm⁻¹ about
    σ²/ν̃₀ red of its power peak: 37 cm⁻¹ for a 515 nm band 2000 cm⁻¹ wide.
- **Quantum yield:**
  - `fluor_quantum_yield_rates(k_r, k_nr)`;
  - `fluor_absorptance(A)`, which is 1 − 10^(−A), exact to the last digits at small A;
  - `fluor_quantum_yield_relative`, the comparative method against a standard (IUPAC, Brouwer
    2011), with F in photons and the absorbed fraction 1 − 10^(−A) in place of A. That corrects
    the absorbed fraction only: the method still needs A < 0.1, for the inner-filter effects
    no formula undoes.
- **The Donaldson matrix:** `fluor_donaldson(reflectance, absorptance, emission, Φ, start, step,
  n, mode, err_out)` builds the re-radiation matrix of a fluorescent surface on a wavelength
  grid. `fluor_donaldson_at` reads it and `fluor_donaldson_apply` applies it to an incident
  spectrum.
  - Each column returns Φa photons per photon absorbed. In energy that is Φaλ_i/⟨λ⟩, less by
    the Stokes loss.
  - `FLUOR_ALL` keeps the whole emission band at every excitation (Kasha and Vavilov). Excited
    on the red edge, a column can then return more energy than it absorbed: anti-Stokes
    emission, real, paid for in heat.
  - `FLUOR_DOWN` keeps only emission at or beyond the excitation wavelength, so energy is never
    gained.
- **Förster transfer:**
  - `fret_efficiency`, and its inverse `fret_distance`;
  - `fret_efficiency_lifetimes` and `fret_rate`;
  - `fret_forster_radius(κ², Φ_D, n, J)`, from R₀⁶ = 9000 ln 10 κ²Φ_D J/(128π⁵N_A n⁴), which
    is 0.0210842 (κ²Φ_D J n⁻⁴)^(1/6) nm;
  - `fret_overlap_integral`, J in M⁻¹ cm⁻¹ nm⁴, with the donor's emission in photons.
- **Refusals.** A function that returns an `Spd` or a matrix gives 0 with an error code; a
  scalar function gives NaN. Refused inputs:
  - an `Spd` that is null, has no values buffer or no samples, holds more than 2²⁸ samples, or
    has a wavelength that is not finite and positive;
  - a reflectance or absorptance outside [0, 1], or summing past 1;
  - a negative or non-finite emission sample, or an emission that sums to 0;
  - a quantum yield outside [0, 1];
  - κ² outside [0, 4];
  - a result that overflows.

  `fluor_donaldson` checks all of these before it allocates its n² matrix, so a refusal costs
  no memory, and no function keeps a scratch buffer. A zero comes back as +0.

### Validation
- **50-digit closed forms:**
  - a band Gaussian in wavenumber, its values and unit area;
  - its peak, per cm⁻¹ at ν̃₀ and per nm at ν̃* = (ν̃₀ + √(ν̃₀² + 8σ²))/2;
  - the Stokes shift between an excitation profile and an emission density;
  - 1 − 10^(−A) at twelve absorbances, on both sides of the series switch;
  - the comparative yield;
  - R₀ from the exact N_A;
  - the overlap integral of two bands Gaussian in wavelength, from the moments of their
    product, m⁴ + 6m²v + 3v², to 1e-13.
- **Peak accuracy:**
  - per cm⁻¹ exact to 1e-15;
  - per nm within 1.6e-4 nm at 5 nm steps and 0.004 nm for 900 and 1200 nm bands at 10 nm;
  - for a profile, exact.
- **Literature:**
  - CODATA's 8065.544 cm⁻¹ per eV;
  - Lakowicz's 0.211 Å and IUPAC's 2.108×10⁻² nm for R₀'s prefactor;
  - Brouwer (IUPAC 2011) for the comparative yield. Its n² direction and F in photons were
    confirmed against the text by the review.
- **spectral_core's `photon_energy`:** photons times photon energy is the power back.
- **Invariants of the Donaldson matrix** that share no formula with the module:
  - photons are conserved column by column, Φa per photon, to 1e-14, and over D65 as a whole;
  - each column returns energy Φaλ_i/⟨λ⟩;
  - a column has the emission's shape, diagonal included;
  - the luminescence is rank one;
  - FLUOR_DOWN zeroes everything above the diagonal and gains no energy;
  - Φ = 0 gives diag(R) exactly;
  - one sample of light in returns its column;
  - a 1 nm emission against a 5 nm matrix conserves photons to 1.1e-12;
  - the fluorescent sample is more than 5% brighter in Y under D65.
- **Mutation:** 76 mutants of the final code; 75 are killed. They include one that restores each
  defect the review found, every one of which the suite now fails. The survivor drops the
  Donaldson grid's overflow check, which the entry-size check after it then makes. Three earlier
  sweeps found nine gaps, now tested:
  - the 2²⁸-sample cap;
  - a NaN away from the peak;
  - two equal maxima;
  - one bad donor or acceptor value among good ones;
  - a photon grid past 1.8e308;
  - a band width whose height overflows;
  - an emission whose entries would overflow.

### Fixed during the release's verification (never shipped)
An independent review confirmed every constant to the bit against the exact CODATA values. It
also independently derived the Donaldson kernel and the photon units in J, and found the
following wrong. Each fix has a test that fails on the first cut.
- **The cm⁻¹ and eV Stokes shift was wrong in kind.** It converted the excitation spectrum per
  cm⁻¹ as if it were a density. An excitation or absorption spectrum is a response per photon,
  and peaks at one point on either scale. For a fluorescein-like pair it read 879.6 cm⁻¹ where
  the shift is 990.7, 11% low. The same error ran through the band generator, which made every
  band a density; it now has `FLUOR_BAND_PROFILE` for absorption.
- **An `Spd` without a values buffer crashed four entry points (SIGSEGV).** The reflectance,
  absorptance, incident spectrum and acceptor were checked only for a null handle. An empty or
  negative-step `Spd` was also accepted silently: a Donaldson matrix of zeros, J = 0. Every
  `Spd` input is now checked as the emission was.
- **The peak finder returned plausible wrong peaks.** On a saturated top it gave the plateau's
  blue end per nm and its red end per cm⁻¹, 21 nm apart, and it picked the first of two equal
  maxima. Both are now NaN. Noise is documented: the fit is local and smooths nothing.
- **A refused 2048-wide Donaldson matrix leaked 32 MiB.** The matrix was allocated before R and
  a were checked. Every build also leaked an emission scratch, and every apply an input
  scratch. Now every check comes first, column 0 serves as the scratch, and apply accumulates
  column by column with the same order of sums.
- **The comparative yield's doc** said the absorbed fraction makes it hold at any absorbance.
  Brouwer requires A < 0.1, for inner-filter effects.
- **The per-nm peak's accuracy claim**, 3.1e-5 of a step, failed outside the tested centres: 3.6×
  at 900 nm. It was re-measured over the whole stated range, at 4e-4.
- **Overflow and subnormals got past refusals,** returning NaN or ∞ with no error:
  - a Donaldson grid at 1e308;
  - a band width of 3e-309;
  - a photon grid past 1.8e308;
  - `fret_distance` at E = 5e-324;
  - `fret_rate` overflowing on the way to a finite 1e60.
- **−0 came back** from `fluor_quantum_yield_rates`, `fluor_absorptance` and
  `fret_forster_radius`.
- **`fluor_absorptance` was 7 ulp out** just above its series switch at A ln 10 = 2⁻⁵. The
  series now runs to 1, where 1 − e⁻ˣ no longer cancels.
- **Test gaps:**
  - no excitation profile, and no ties, plateaus or a wider peak range;
  - no `Spd` without a values buffer;
  - no −0;
  - the anti-Stokes check tested Φa, not the absorbed energy itself;
  - the diagonal check used the module's own formula.

### Changed
- **Docs:**
  - README;
  - `docs/architecture/overview.md`: spectral 2232 → 2453 tests, 32 science modules;
  - `math.md`;
  - the upgrading guide;
  - the audit's shipped list;
  - the roadmap: the 2.15.0 row is gone and 2.16.0 leads.
- **CLAUDE.md:** `cyrius audit` exits 0 even when the bench fails to compile, which this release
  hit, so the gate now reads its bench section too.
- **`tests/prakash.bcyr`** gains four rows.
- **`dist/`:** `prakash.cyr` 19607 → 20267 lines, `prakash-ai.cyr` 19908 → 20568; the `.deps`
  sidecars are unchanged.

### Performance
- **New rows:**
  - `fluor/peak_nm`, 1.07 µs: an 81-sample band;
  - `fluor/donaldson_81`, 67.1 µs: an 81×81 matrix;
  - `fluor/donaldson_apply_81`, 27.8 µs: that matrix applied to D65;
  - `fret/overlap_401`, 23.7 µs: a 401-sample overlap integral.
- **Existing rows are unchanged.** Three interleaved rounds against 2.14.0 at load ~4:
  - per-row median ratio 1.0000 in every round, geomean 0.995;
  - nine rows past ±10%:
    - four are 1–2 ns steps on rows of 8–13 ns;
    - `wave/bessel_j1` read 59 → 52 ns, in a module this release does not touch;
    - four atmosphere rows are 3–5 ns faster. That is code placement: the new module sits
      ahead of them in the binary, as `wave_focus` did in 2.13.0.

## [2.14.0] - 2026-11-02 — Fifth-order aberrations

Closes the 2.14.0 roadmap row and the stretch goal of
`docs/research/physics-completeness-audit.md` §4. Until now prakash's aberrations were third
order only, and for a single thin lens with the stop at the lens. This adds both the third and
the fifth order for any `Prescription`, surface by surface:
- the Seidel sums;
- the twelve fifth-order coefficients of Buchdahl's theory, in Rimmer's letters, each split
  into what the surface makes on its own and what it makes from the aberration it is handed.

New API only: nothing existing changes value or signature. Toolchain unchanged, cyrius 6.7.18.

Suite **12,213 → 13,460 assertions across 38 suites**, 0 failed; `cyrius audit` exits 0;
`deps --verify` 114/114; `#must_use` 514 → **520**, 0 lost; reference coverage **530/530**.
Benchmarks 178 → **180**.

### Added — third- and fifth-order sums (`lens_aberration`, new module)
- **`aberr_sums(prescription, marginal, chief, err_out)`** takes a prescription and its
  paraxial marginal and chief rays (`ParaxialRay`: height at the first vertex, n·u in object
  space). It returns an `AberrSums` holding every surface's coefficients and the system's.
- **Accessors**, by surface index or `ABERR_SYSTEM`:
  - **`aberr_third(ab, surface, k)`:** B, F, C, Π, E — spherical, coma, astigmatism, Petzval
    and distortion (`ABERR3_*`).
  - **`aberr_seidel(ab, surface, k)`:** Welford's S_I to S_V.
  - **`aberr_fifth(ab, surface, k, part)`:** B₅, F₁, F₂, M₁–M₃, N₁–N₃, C₅, Π₅, E₅ (`ABERR5_*`).
    `part` is `ABERR_INTRINSIC`, `ABERR_INDUCED` or their sum, `ABERR_TOTAL`.
- **`aberr_transverse(ab, px, py, h, order, out)`** evaluates the system's ε_x and ε_y at a
  pupil and field point, to third order or to fifth.
- **`aberr_marginal_ray` and `aberr_chief_ray`** build the two rays for a stop on a surface's
  vertex plane. The object is at a finite distance or at infinity; the field is an object
  height or the tangent of the field angle.
- **The expansion** is Rimmer's, as J. Sasián gives it (OPTI 517, "Higher-order aberrations"),
  written out in the module header and `docs/architecture/math.md`.
- **Coordinates.** A ray is ρ⃗ times the marginal ray plus H times the chief ray, as a line in
  object space in height and direction tangent:
  - ρ⃗ is the fractional entrance-pupil coordinate;
  - H is the fractional object height, or for an object at infinity the fractional tangent of
    the field angle;
  - ε is measured at the paraxial image plane, from the paraxial image point.

  Every coefficient is a length, the aberration at ρ = H = 1.
- ⚠ **A term odd in H takes its sign from the chief ray,** as the image point H·ȳ′ does: read
  it against the sign of ȳ′, `AberrSums_image_height`. With ȳ′ > 0, E < 0 is barrel
  distortion. `aberr_chief_ray` reads a positive field from opposite sides for the two kinds
  of object, as lens design programs do: a positive object height is above the axis, a
  positive field slope a ray rising from below.
- **How (Buchdahl's method).** Ray coordinates are taken on each surface's tangent plane, with
  direction tangents times n. In those variables transfer between surfaces is exactly linear.
  - A ray's coordinates against the paraxial marginal and chief rays, from Lagrange brackets,
    then change only at a refraction. So ε is ȳ′ times the sum of those changes, exactly.
  - Each refraction is expanded by truncated-series arithmetic on the exact ray-sphere
    intersection and Snell's law, so no fifth-order formula is typed in.
  - The **induced** part is the surface's third order responding to the image and pupil
    aberrations of every surface before it.
- ⚠ **The split between surfaces** follows from those variables, and another program's surface
  contributions may differ from these by terms that cancel in the total. The system totals do
  not depend on it.
- **Refusals,** each returning 0 with an error code (NaN from an accessor):
  - an empty or null prescription;
  - a refractive index that is not finite and positive;
  - a radius of 0 or NaN;
  - rays that are not finite, or whose Lagrange invariant is 0;
  - an image at infinity, `PK_ERR_DIVISION_BY_ZERO`, or a stop on an image of the object:
    either one to within 2⁻⁴⁰ of the terms the slope or height was formed from;
  - a result that overflows.

### Validation
- **The roadmap's pin, the real-ray residual.** The library's own `trace_sequential` traces
  rays through the triplet, singlet, doublet and immersed systems. What is left of their error
  after the third and fifth order are taken away shrinks by 2⁷ each time ρ and H halve, at
  128 ± 8; a fifth order that was wrong would leave 2⁵. At ρ = H = 0.1 the real error less
  the third order is the fifth order to 2%.
  - Buchdahl's coefficients are transverse, so this residual is the transverse one. The third
    order it subtracts is the Seidel sums' third order.
- **A 100-digit real-ray trace,** by 3D vector refraction, not the expansion the module uses.
  From it, by Richardson extrapolation:
  - the system coefficients, from where rays meet the paraxial image plane;
  - each surface's whole contribution, from the change in the ray's coordinates across it;
  - its intrinsic part, from that surface alone fed the paraxial line.

  Seven systems:
  - a seven-surface Cooke-type triplet with a dummy stop plane, at 20°;
  - a singlet behind a remote stop, with a finite object;
  - a cemented doublet;
  - an object in water;
  - an object in water with the stop between two lenses;
  - an aplanatic surface;
  - a plate in a converging beam.

  Every coefficient is within 1.3e-15 (third order) or 1.2e-14 (fifth) of the largest surface
  term of its order.
- **Welford's per-surface Seidel sums** equal each surface's third order here: to 1e-99 for
  the algorithm run in 100-digit arithmetic, and to 1.3e-15 for the module.
- **Closed forms that share nothing with either:**
  - a plate in a converging beam, all seventeen coefficients, from the exact displacement
    (d/N)T⃗((1 + k|T⃗|²)^(−1/2) − 1), k = 1 − 1/N²;
  - an aplanatic surface's B = F = B₅ = F₁ = F₂ = 0.
- **Symmetries:**
  - doubling every length doubles every coefficient exactly;
  - turning the chief or the marginal ray around flips exactly the terms odd in H or in ρ.
- **Mutation:** 73 mutants of the final code; 70 are killed. The three survivors change nothing
  a caller can see:
  - one alters γ's constant term, which only the discarded first-order part reads;
  - one takes F from q_a, which equals p_b/2 identically;
  - one drops the early refusal of a NaN thickness, which the final finiteness check still
    makes.

  Two earlier sweeps found gaps, now closed:
  - expanding a surface between equal indices instead of skipping it went unseen, because
    both test cases were flat;
  - a scale term in the afocal test duplicated another, and is gone.

### Fixed during the release's verification (never shipped)
An independent review checked the module against its own 90-digit real-ray trace over 13
systems. It found the physics right and the following wrong. Every code fix has a test that
fails on the first cut.
- **The sign of the field was mis-stated.** The header said the field point lies on +y. In
  fact a term odd in H takes the chief ray's sign, and `aberr_chief_ray` puts a positive field
  on opposite sides for the two kinds of object. Documented now (above); the code was right.
- **A distant finite object's chief ray lost digits.** Its height was field + d·ū, a
  difference of nearly equal terms:
  - 1.9e-9 out at d = 1e8;
  - 3.9% out at d = 1e15, where E came back 9% wrong with no error.

  It is now field·y₂/d.
- **Rounding defeated two refusals that tested for exactly 0:**
  - a system afocal to 1 ulp came back with an image 2.9e17 away and B = −2.5e12;
  - a stop 2 ulps short of a focus came back with a marginal ray 1.35e16 high.
- **Zeros came back as −0** whenever ȳ′ or n′u′ was negative: in a row that refracts nothing,
  in its Seidel sums, and in `aberr_transverse` at the image point. They are now +0.
- **`aberr_chief_ray`'s doc claimed an object-space telecentric stop is refused.** With a
  finite object it is accepted, and its ray is right. At infinity the same stop is on the
  object's image, which is refused.
- **Test gaps:**
  - no finite object had a remote stop, so three mutants of the helpers survived;
  - 13 assertions could not fail: ε_x at px = 0, and a sign check on the test's own constant;
  - the plate was pinned on 2 of its 17 closed forms;
  - there was no system Seidel pin and no negative-index refusal.

### Changed
- **Docs:**
  - README;
  - `docs/architecture/overview.md`: lens 358 → 1605 tests, 31 science modules, a fifth
    cross-group dependency;
  - `math.md`;
  - the upgrading guide;
  - the audit's shipped list;
  - the roadmap: the 2.14.0 row is gone and 2.15.0 leads.
- **`tests/prakash.bcyr`** gains two rows.
- **`dist/`:** `prakash.cyr` 18810 → 19607 lines, `prakash-ai.cyr` 19111 → 19908; the `.deps`
  sidecars are unchanged.

### Performance
- **New rows**, on the test triplet (seven surfaces, one a dummy stop):
  - `aberration/sums_triplet`, 25.1 µs: every surface's Seidel and fifth-order terms,
    intrinsic and induced, and the system's;
  - `aberration/transverse_fifth`, 114 ns.
- **The series product is inlined.** It was three helper calls per coefficient, 122 ns a
  product; inlined, it is 46 ns. The order of operations is unchanged, so the results are
  identical to the bit: over 4,000 random products, aliasing included, and over all 800
  coefficients and evaluations of the six original test systems. Measured in one binary, `aberr_sums` on the triplet went 33.96 → 24.97 µs
  (−26.5%), with an A/A pair at 24.96 µs.
- **Existing rows are unchanged.** Three interleaved rounds against 2.13.0 at load ~4:
  - per-row median ratio 1.0000, geomean 1.0035;
  - four rows past ±10%. Three are a 1 ns step on rows of 7–11 ns, and
    `atmosphere/king_factor` sits at both 21 ns and 26–28 ns in either tree.

  Seven earlier rounds, run at load 10–15 from other sessions, swung 0.80–1.17 between rounds
  and are not a measurement.

## [2.13.0] - 2026-11-02 — Vectorial focusing

Closes the 2.13.0 roadmap row and the gap `docs/research/physics-completeness-audit.md` §14
recorded: all of prakash's diffraction was scalar. Near the focus of a lens of high numerical
aperture a scalar theory is wrong in kind, not only in size. The lens tilts the field of every
ray it bends, so a linearly polarized beam focuses to a spot that is longer along its
polarization and has a field along the axis, and a radially polarized one to a spot whose axial
field is the strongest part of it. New API only: nothing existing changes value or signature.
Toolchain unchanged, cyrius 6.7.18.

Suite **10,376 → 12,213 assertions across 37 suites**, 0 failed; `cyrius audit` exits 0;
`deps --verify` 114/114; `#must_use` 511 → **514**, 0 lost; reference coverage **523/523**.
Benchmarks 173 → **178**.

### Added — vectorial focusing (`wave_focus`, new module)
- **`focus_new(na, n1, n2, lambda0, focal, pupil, fill, err_out)`** describes an aplanatic lens
  and its pupil. The pupil is uniform, Gaussian, or a doughnut, the radial profile that radial
  and azimuthal beams carry. NA may equal n₂, a 90° half-angle.
- **`focus_from_beam(beam, na, n1, n2, focal, pupil, err_out)`** takes the pupil from a
  `GaussianBeam` at the lens:
  - its radius;
  - n₁ times its wavelength, as λ₀;
  - its wavefront curvature, as a phase across the pupil.

  A diverging beam therefore focuses past f, by (n₁/n₂) f²/R at low NA, as the lens equation
  says.
- **`focus_integrals(lens, rho, z, out)`** gives the six Richards-Wolf integrals: I₀₀, I₀₁,
  I₀₂, I_ρ, I_z and I_φ (Novotny & Hecht §3.6; Youngworth & Brown, Opt. Express 7, 77 (2000)).
- **`focus_jones`, `focus_linear`, `focus_radial`, `focus_azimuthal`** write the field at
  (ρ, φ, z) into a `ray_prt` `PrtField`. A Jones vector covers linear polarization at any angle,
  circular and elliptical. **`focus_intensity`** is |E|².
- **Conventions:**
  - Time dependence is e^(−iωt), as in `ray_prt`; fields from `wave_beam`, which uses
    e^(+iωt), are the complex conjugates.
  - z is positive downstream from the geometric focus, and the common e^(ikf) is dropped.
  - Fields are in units of the pupil amplitude E₀, with A = (kf/2)√(n₁/n₂) E₀.
- ⚠ **The overall sign is Kirchhoff's, not a textbook's.** Goodman's kernel e^(ikd)/(iλd) puts
  −i e^(ikf) πa²E₀/(λf) at a thin lens's focus, so an x-polarized field is −iA(…). Two tests
  pin it:
  - Fraunhofer's phase −i at low NA;
  - the paraxial Gaussian beam through the focus, Gouy shift included.
- **Its own J₀, J₁ and J₂,** to 5.5e-16 absolute: power series below 2, Chebyshev series to 8,
  and Hankel's P and Q above, fitted in 50-digit arithmetic. `wave_airy`'s `bessel_j1` is a
  1e-7 fit and is unchanged.
- **Numerics:**
  - θ = θ_top − ψ² keeps √cos θ smooth even at NA = n₂, and each integral is composite
    16-point Gauss-Legendre in ψ.
  - Panels follow the phase the integrand turns through, at 12 rad a panel. Against four times
    as many panels, 24 rad still agreed to 6e-15 and 32 rad lost four digits.
  - A Gaussian or doughnut pupil adds β·θ_top panels for its own width. Half that many still
    converge; a quarter lose five digits.
- **Refusals,** each answering NaN rather than a number:
  - NA outside (0, n₂];
  - an input that is not finite and positive;
  - sin θ_top or A below 2⁻²⁰⁰, where the integrands underflow;
  - a point at |z| ≥ f or ρ ≥ f, which is at or behind the lens;
  - a point needing more than 2048 panels (at NA 0.9 in air, 1744 wavelengths off the axis or
    1938 along it);
  - |z| past 2⁵² wavelengths;
  - an azimuth of 2⁶³ or more;
  - a field that overflows.
- ⚠ **The Fresnel number is not checked.** Debye's approximation holds where a²/(λf) is large.
  A 50 µm aperture with a 1 m focal length gets an answer, and it is not that lens's field.

### Validation
- **60-digit integrals** at 32 generic points over ten lenses: tanh-sinh directly in θ, with
  power-series Bessel functions, every input the exact value of the double the test passes.
  - Coverage: NA 0.001 to NA = n₂, oil and water immersion, n₁ ≠ n₂, all three pupils, a
    Gaussian cut inside the aperture, a curved beam, and points to 41 wavelengths off the axis
    and 97 along it.
  - Measured error: within 1.3e-15 of |I₀₀(0, 0)| near the focus, plus 4e-16 of it per
    wavelength of defocus. That second part comes from forming n₂z/λ₀ in doubles, two
    roundings, the same at every node.
- **At NA 0.001 the integrals span eight decades,** and each one is pinned to 2e-15 of itself.
  1 − cos θ is 5e-7 there, so forming it by subtraction would cost I₀₂ ten digits.
- **The field formulas,** against a brute-force sum over the plane waves leaving the lens. The
  sum turns each field vector ray by ray and uses no Bessel function and no closed φ integral.
  x, y, radial, azimuthal and a curved pupil all agree to 1e-14.
- **Maxwell:** ∇·E = 0 by fourth-order finite differences, to 4e-10 of the terms, for x,
  elliptical, radial and azimuthal input. No formula in the module's header enters this check,
  so a sign error made in the header and the code alike would still read ~1.
- **Closed forms:**
  - Uniform I₀₀(0, 0) = (2/3)(1 − cos^{3/2} α) + (2/5)(1 − cos^{5/2} α).
  - Fraunhofer: −iπa²/(λf), size and phase.
  - At NA 0.001, the Airy pattern (through `wave_airy`'s `airy_pattern`) and the on-axis
    sinc²(u/4), both to 5e-7; the deviation scales as NA².
  - The paraxial Gaussian beam E₀ q_L/(q_L + f + z) e^(ikz) on the axis, from −10 mm to +3 mm,
    to 1%.
  - Parseval: the focal plane carries the pupil's power, to 1e-14, for linear, radial and
    azimuthal light.
  - The lens equation for a curved beam's focus, to 1%, at n₁ = 1.2 and n₂ = 1.33.
- **Literature:** Dorn, Quabis & Leuchs (arXiv:physics/0310007) give half-maximum spot areas at
  NA 0.9. For uniformly lit linear polarization they print 0.31λ², and this gives 0.3139. For the
  axial field of radial polarization alone they print 0.2λ², and this gives 0.2013.
- **Relations:**
  - circular light gives |E|² independent of φ;
  - y-polarized light is x-polarized light turned 90°;
  - a real pupil gives I(ρ, −z) = conj I(ρ, z);
  - a linear spot is longer along its polarization.
- **Mutation:** 41 mutants of the new code; 40 are killed. The survivor removes the azimuth
  guard, and the overflow check then refuses the same input with NaN, only after the integrals
  rather than before, so it is equivalent.

### Fixed during the release's verification (never shipped)
An independent review; every fix has a test that fails on the first cut.
- **The overall sign was wrong.** The first cut followed the form +iA e^(−ikf), so every field
  was the negative of the physical one. Relative phases were right, so the brute-force
  reference, which copied the same prefactor, could not see it.
- **The panel rule for a Gaussian or doughnut pupil was too coarse near NA = n₂:** 3e-12 where
  1.3e-15 was claimed. In ψ the pupil's width scales as 1/(β√θ_top), so the panels it needs scale
  as β·θ_top, not β sin θ_top/2. No test lens was in that region; two now are.
- **J₀ was 1.2e-15 out below 2,** where the Chebyshev sum rounds at its end point, against a
  stated 6e-16. Twenty-one pinned points had missed it. The power series has 1.1e-16 there.
- **Five refusal gaps:**
  - an azimuth past 2⁶³ gave NaN with success;
  - nothing refused a point behind the lens;
  - NA 1e-200 gave a field of exactly 0;
  - 2A could overflow after A was accepted;
  - `focus_from_beam` formed f², which underflowed to a pupil phase of 0 where the true one was
    2.5e39 cycles.

### Changed
- **Docs:**
  - README;
  - `docs/architecture/overview.md`: wave 3295 → 5132 tests, 30 science modules, and a fourth
    cross-group dependency;
  - `math.md`;
  - the upgrading guide;
  - the audit's shipped list;
  - the roadmap: the 2.13.0 row is gone and 2.14.0 leads.
- **`tests/prakash.bcyr`** gains five rows.
- **`dist/`:** `prakash.cyr` 18088 → 18810 lines, `prakash-ai.cyr` 18389 → 19111.

### Performance
No existing path changed. Three trees ran interleaved for five rounds, rotating which went
first: this one, 2.12.0, and this one with `wave_focus` included last in the bench binary.
Per-row medians over 173 rows: median **+0.00%**, geomean 1.0017.
- Three atmosphere rows read 3 ns slower in every round: `rayleigh_cross_section` 8 → 10 ns,
  `rayleigh_scattering_coefficient` 13 → 16 ns and `optical_depth_rayleigh` 17 → 21 ns.
- Built with `wave_focus` last, they read 8, 13 and 17 ns again. So the shift comes from code
  placement, not code, and `lens/optical_power`'s +12% moves the same way.
- `ray/reflect_2d` reads 3 ns faster in both builds; nothing in its path changed either.

| New row (load 2.5, median) | Time |
|---|---|
| `focus/bessel012_small`, x = 5.52 | 234 ns |
| `focus/bessel012_large`, x = 133.7 | 417 ns |
| `focus/integrals_near`, NA 1.3 oil, 0.23λ off the axis: 4 panels, 64 nodes | 20.0 µs |
| `focus/integrals_far`, 10λ off, 3λ along: 24 panels | 247 µs |
| `focus/linear_field`, the near point | 20.1 µs |

A node costs ~310 ns near the focus, where the Bessel functions are power series, and ~640 ns
past x = 8, where they are Hankel's.

## [2.12.0] - 2026-11-01 — 3×3 polarization ray tracing

Closes the 2.12.0 roadmap row and the gap `docs/research/physics-completeness-audit.md` §13
recorded: `trace_sequential_polarized` tracked scalar s/p transmittance from the real
coefficients, and the polarization state of a ray had no representation at all. A ray now
carries a 3D electric field through Chipman's matrix, with complex Fresnel coefficients,
parallel transport, diattenuation and retardance. New API only: nothing existing changes
value or signature. Toolchain unchanged, cyrius 6.7.18.

Suite **9645 → 10,376 assertions across 36 suites**, 0 failed; `cyrius audit` exits 0;
`deps --verify` 114/114; `#must_use` 501 → **511**, 0 lost; reference coverage **515/515**.
Benchmarks 168 → **173**.

### Added — complex Fresnel amplitudes (`ray_fresnel`)
- **`fresnel_amplitudes(n1, n2, k2, cos_i, out)`** writes the complex r_s, r_p, t_s, t_p of
  one interface, plus the flux factors that turn |t|² into power, into a
  `FresnelAmplitudes` the caller owns. It covers dielectrics, absorbers and total internal
  reflection. R + T = 1 at every angle, into an absorber too.
- **Conventions:** e^(−iωt) and ñ = n + ik, as `multilayer_rta`; Chipman's sign, so r_p = −r_s
  at normal incidence and a perfect conductor has r_s = −1, r_p = +1.
- **Numerics:** r_s and r_p avoid the cancellation in their numerators, so a weak interface
  keeps its digits, and q² = (ñ² − n₁²) + (n₁c)² never forms sin θ, so two equal media
  give r = 0, t = 1 exactly down to grazing incidence.
- **Refusals:** gain, an index outside the `multilayer_rta` range, cos_i outside (0, 1], and
  n₁ cos_i under 2⁻⁵⁰⁰, where the flux factor overflowed so R + T = 1 could not hold.

### Added — polarization ray tracing (`ray_prt`, new module)
- **`prt_refract` and `prt_reflect`** give one surface's P and Q from a unit k, any unit
  normal and the media, into a reusable `PrtStep`. Fold mirrors and prisms work here, which
  `OpticalSurface` cannot express since its surfaces are all perpendicular to z.
- **`P = a_s ŝŝᵀ + a_p p̂′p̂ᵀ + k̂′k̂ᵀ`** (Yun, Crabtree & Chipman, Appl. Opt. 50, 2855 (2011)),
  applied to a complex 3D field by `prt_apply`, chained by `prt_multiply`.
- **`prt_surface`** builds a surface from amplitudes you supply, for a coating. They are
  taken on trust; the geometry is checked.
- **`trace_sequential_prt(ray, surfaces, mirrors, err_out)`** carries P, Q and the flux
  through a `vec` of `OpticalSurface`, returning `PrtTraceHit`s. `mirrors` is 0 or a `vec` with
  a `ComplexMedium` per reflecting surface, so `complex_gold_550nm()` makes a gold mirror
  and `complex_dielectric` a surface with total internal reflection. On a purely refracting
  real-index path complex coefficients collapse to real ones, so this is where they matter.
- **`prt_transmittance`, `prt_jones`, `prt_diattenuation`, `prt_retardance`** read a path.
- **Geometry is not retardance.** A fold mirror turns a state with no physical phase shift, and
  P cannot tell the two apart. Q is the same chain for a nonpolarizing system, and QᵀP in
  the transverse plane is a 2×2 Jones matrix with the geometry gone.
- ⚠ **A reflection's Q carries −1 on p**, Lam's Eqs. 4.5–4.6 (*Anisotropic Ray Trace*,
  Univ. Arizona 2015), so retardance is measured from an ideal mirror. A normal-incidence
  mirror reads 0, not a half wave. An odd number of reflections reads π away from a bare
  arg(r_p/r_s): one critical-angle TIR reads π, and a Fresnel rhomb, with two, reads 90°.
- ⚠ **A noise floor, stated:** P keeps k̂′k̂ᵀ at unit size, so its rounding is absolute. Under
  ~1e-12 of the input amplitude, diattenuation and retardance answer NaN rather than a number
  made of rounding. 200 bounces in a gold guide get there, and a true value is unreadable
  a few dozen bounces further on.

### Validation
- **Maxwell:** 30 interface pins from the tangential boundary conditions, solved as a 6×6
  system in 60-digit arithmetic with the surface in a generic orientation: no Fresnel
  formula, no s/p split.
- **Whole paths:** three chains through that solver, geometry by Householder and Rodrigues,
  diattenuation and retardance by numpy's SVD, agree to 1e-12.
- **Literature:** Lam's worked gold mirror, all nine complex elements of P (pp. 121–122);
  Born & Wolf's TIR phase and the Fresnel rhomb's quarter wave at 54°37′, n = 1.51; her
  corner cube's 0°, 120° and 240°.
- ⚠ **Lam's printed gold index does not match her results.** 0.718 + 4.749i gives |r_s| = 0.969
  where she prints 0.992. n = 0.172 with her k reproduces all five of her numbers to ~1e-4
  and is what gold has near 765 nm, so her formalism stands and the index looks like a
  typo. She also uses e^(+iωt), so her P is the conjugate of prakash's. The test says both.
- **Relations:** |r|² = `fresnel_*_complex`; R and T = `multilayer_rta` with no layers; hit
  points = `trace_sequential`; T_s, T_p = `trace_sequential_polarized` on a meridional ray.
- **Mutation:** 22 mutants of the new code, all killed. A surviving one showed the tracer's
  "skew" test ray was meridional, since a ray from the axis keeps every normal in one plane,
  and rotations about one axis commute. It now starts off the axis.

### Fixed during the release's verification (never shipped)
Two independent review rounds, plus this release's own testing. Every fix has a test that
fails on the first cut.
- **`prt_jones` applied Q instead of Qᵀ.** Diagonal cases cannot see it; numpy's SVD did.
- **`ŝ` was noise near normal incidence:** every element of P wrong at 2e-16 rad, five digits
  gone at 1e-6 rad, because k × η is mostly rounding there. Tidy test vectors hid it.
- **A legal ray straight down a normal was refused about one time in six**, because
  k·k rounds above 1 and the cosine was not clamped.
- **Retardance answered numbers it should have refused.** A guard relative to the larger
  singular value passed absolute noise: a zero singular value at 1e-5 read 2.1416 rad.
- **`f64_min(NaN, 1)` is 1**, so a clamp turned an overflow into D = 1, and retardance read
  1.5708 at amplitude 1e80. J is now scaled, and neither depends on amplitude.
- **k′ was not kept unit,** so a light guide fed its own k′ was refused at bounce 1691, and at
  n₁/n₂ = 100 the refracted direction broke Snell's invariant by 1e-12. It now comes from
  the tangential part of k, since a cosine near 1 cannot resolve a small angle.
- **`prt_surface` accepted impossible geometry,** first everywhere, then near normal, where
  an unnormalised check passed a k′ 37° out of the plane of incidence.
- **Between equal media at grazing incidence** q came out 0 and t_s = 2.
- **Mirror hits reported R = 0,** from the non-refracting copy of the surface that gives them
  their geometry; the test compared the value with itself.

### Changed
- **`docs/architecture/overview.md`'s per-module test counts** had drifted across recent
  releases. Recomputed from the suites: ray 2064, wave 3295, serialize 62. README's and
  overview's assertion totals had also gone stale at 2.11.0, the miss being that release's.
- **Roadmap:** the row is gone and 2.13.0 leads. The audit's finding moves to its shipped list.
- **`tests/prakash.bcyr`** gains five rows.
- **`dist/`:** `prakash.cyr` 17172 → 18088 lines, `prakash-ai.cyr` 17473 → 18389.

### Performance
No existing path changed. Both trees interleaved seven rounds, alternating which ran first,
per-row median over 168 rows: median **+0.37%**, geomean 1.0033. Individual rows spread ±25%
at this load (14), so nothing is claimed for them.

⚠ **Medians, not minimums, under load.** A row is bimodal there, two levels ~2× apart, and a
min-of-4 read +99% on `fiber/sellmeier_group_index`, which this release does not touch, from
one lucky window on the other side. `CLAUDE.md` now says so.

| New row | Typical, load 14 | Quiet window |
|---|---|---|
| `ray/fresnel_amplitudes` | 415 ns | 212 ns |
| `prt/reflect` | 1.02 µs | 568 ns |
| `prt/refract` | 1.15 µs | 595 ns |
| `prt/trace_singlet` (a skew ray, two surfaces) | 7.4 µs | 3.7 µs |
| `prt/retardance` | 1.35 µs | 732 ns |

## [2.11.1] - 2026-11-01 — cyrius 6.7.18, hisab 3.4.1, and JSON decoders that refuse what they used to guess

Toolchain **6.7.9 → 6.7.18**, hisab **3.4.0 → 3.4.1**, sakshi **2.5.8 → 2.5.10**, and
from the 6.7.18 stdlib snapshot bayan **1.5.13 → 1.11.1**, sandhi **1.10.9 → 1.13.7**,
sigil **3.13.11 → 3.13.15**; ganita stays 1.2.15. Each is the newest tag upstream, read
from the GitHub API, and hisab 3.4.1 pins 6.7.18 itself, so here "latest" and "pinned"
are the same set. No formula or API changed. `*_from_json` got stricter, through bayan.

Suite **9634 → 9645 assertions across 35 suites**, 0 failed; `cyrius audit` exits 0;
`deps --verify` 114/114; `#must_use` 501, 0 lost; reference coverage 498/498.
Benchmarks 168.

### Changed — what a consumer sees
- ⚠ **`*_from_json` refuses two malformed inputs it used to decode.** bayan 1.11.1's
  parser is stricter, and each case now reports `PK_ERR_PARSE`. The AI client's
  config and response parsing goes through the same parser.

  | Input | Through 2.11.0 | Now |
  |---|---|---|
  | Duplicate key, `{"r":1,"r":2,...}` | decoded, first value won | `PK_ERR_PARSE` |
  | Leading zero, `{"r":01,...}` | decoded as 1 | `PK_ERR_PARSE` |
  | Leading zero, `{"r":01.5,...}` | decoded as 1.5 | `PK_ERR_PARSE` |
  | Duplicate key inside a prescription surface | `PK_ERR_INVALID_PARAMETER` | `PK_ERR_PARSE` |

  The other 17 documents in the matrix answer as before, including integers outside
  i64, which were already refused. `tests/serialize.tcyr` pins these; all five
  refusal pins fail on 6.7.9.
- **bayan's include closure grew from 24 to 35 files** (`chrono`, `slice`, `hashseed`, the
  `unicode` family). The core bundle's stays free of net and TLS. `cyrius deps` vendors
  them: a real hisab-free project using exactly the README's stdlib list resolved, built
  with the one promised `num_fft` warning and ran. A hand-vendored `lib/` must carry them.
- **Binary size:** `src/main.cyr` 3,701,432 → 4,543,536 B (+23%). hisab's bundle went
  2.64 → 3.66 MB.
- **cyrius.cyml, lib/, cyrius.lock** — pin `6.7.18`, `[deps.hisab]` tag `3.4.1`. 67 files
  changed, none new. 113 files byte-match the 6.7.18 snapshot and `lib/hisab.cyr` matches
  the 3.4.1 tag. The lock holds hisab `d6703c5`, sakshi `569e9f8` and trailer
  `cyrius 6.7.18`.
- ⚠ **`cyrius deps` now exits 1 on a moved pin** instead of half-working. Run `lib sync
  --full --relock` first, then `deps`, delete `cyrius.lock`, and `deps` again.
- **Sidecars:** the override stays, and its stated reason is corrected. bayan's chain now
  reaches `math`, so a bundle with the generated leaves no longer fails on `F64_ONE`.
  It is still refused, on `SK_TRACE` and the unresolved `ganita_*` / `sakshi_*` calls, and
  `check-consumer-link.sh` still fails on the generated sidecar and passes on the
  script's. README's note on what a shorter list breaks is corrected to match.

### Not exposed — checked rather than assumed
- **Optics results** — one program built from the unchanged source under both toolchains,
  ~3 million samples including FFT-backed patterns to n = 1024: **bit-identical**.
- **JSON wire format** — every serialized type is byte-identical.
- **bayan's new refusal of integers outside i64 cannot reach prakash's own output.** A
  whole double past 2⁶³ is written `100000000000000000000.0`, a float. 2,723 values, covering
  ±10⁰–10³⁰⁷, every power of two from 2⁻¹⁰⁷³ to 2¹⁰²², and the edge cases, round-trip with
  0 mismatches. Pinned at 1e20 and 2⁶⁴. ±inf and NaN still encode as `null`, which
  `rgb_from_json` refuses as a missing number, as before.
- **hisab 3.4.1** keeps all 703 public names. `num_fft` gains one `n < 0` guard.
- **sandhi 1.13.7** has no API change for a caller, and sigil's lane change does not
  reach prakash: `src/` calls no `cbank` or EC arithmetic. The `ai` suites pass.
- **The cyrius ≥ 6.6.13 floor** for the JSON surface is unchanged: the consumer gate
  passes at 6.6.13 with that snapshot's own `lib/`.
- **`cyrius lint` still exits 0 with warnings at 6.7.18** — re-verified.

### Performance
**No change is claimed.** Both trees interleaved four rounds, alternating which ran first,
per-row minimum over 168 rows: median **+0.00%**, geomean 1.0050, and no row over 100 ns
moves past ±8%. Spread between two runs of the same tree: median 1.6%.

## [2.11.0] - 2026-11-01 — cyrius 6.7.9, hisab 3.4.0, and long optical paths stop paying for full reduction

Toolchain **6.6.20 → 6.7.9**, hisab **3.3.7 → 3.4.0** (its 6.7.9 release; 3.4.1 pins
6.7.18), sakshi **2.5.7 → 2.5.8**, and from the 6.7.9 stdlib snapshot ganita
**1.2.14 → 1.2.15**, bayan **1.5.12 → 1.5.13**, sandhi **1.10.8 → 1.10.9**, sigil
**3.13.10 → 3.13.11**. It also carries the large-phase repair that 2.10.1 filed as 2.10.2.

Suite **9622 → 9634 assertions across 35 suites**, 0 failed; `cyrius audit` exits 0;
`deps --verify` 114/114; `#must_use` 500 → **501**, 0 lost; reference coverage
**498/498**. Benchmarks 166 → **168**.

### Fixed — long optical paths (`error`, `wave_pattern`, `wave_fabry_perot`)
`interference_pattern` and `fabry_perot_transmittance` formed a phase of k·r radians
and handed it straight to sin/cos. From 2²⁰·π/2 ≈ 1.65e6 rad, a path of 0.14 m at
550 nm, those take full Payne-Hanek reduction at ~525 ns, the cost 2.10.1 recorded.
- **`_prk_cycles_phase(cycles)`** returns 2π·(cycles − ⌊cycles⌋). The whole cycles go
  first, by an exact subtraction, so sin/cos stay on their fast path. Interference
  passes r/λ; Fabry-Perot passes the order 2nd·cos θ/λ, and sin² has period 1 in it.
- **`fabry_perot_transmittance` was wrong at a resonance.** T is exactly 1 there at any
  order. At m = 2²² whole orders and R = 1 − 2⁻³⁰ it returned **0.451**: the unreduced
  sin read a rounding residue where it should read 0, and F ≈ 2⁶² amplified that. It now
  returns 1 exactly, pinned.
- **The new form rounds less:** k·r rounds twice, r/λ once. Against exact rational
  arithmetic over r = 1 mm to 1e9 m at 400–700 nm, the worst phase error is **2.4×
  smaller** at every scale, and Fabry-Perot's 1.7× smaller. Results move by at most
  3.0e-8 relative for interference and 6.3e-8 for Fabry-Perot.
- **No fabricated phase.** Past 2⁵² cycles the fraction is 0 for every argument, so a
  reduced phase would be a confident 0. The unreduced phase goes through instead, and
  `_prk_sin` still reports NaN past 2⁶³ rad. Pinned at λ = 1e-20.
- **Pins, each mutation-checked:** dropping the 2⁵² guard fails 3, `trunc` for `floor`
  fails 1, and the old Fabry-Perot formula fails the resonance pin. ⚠ The interference
  value pin holds to rounding, so the old formula also passes it; the speed gain is
  held by the benchmark row, not by a test.

### Changed
- **The toolchain bump moves no value.** One program built from the unchanged source
  under both toolchains, ~3 million samples including FFT-backed patterns to n = 1024:
  **bit-identical**, and the suite's assertion output is too. The results above are the
  repair's alone.
- **hisab 3.4.0 retires 27 public names; none is prakash's.** prakash calls `num_fft`,
  `num_ifft` and seven `hvec3_*` functions. `num_fft`'s body is unchanged from 3.3.7.
- **cyrius.cyml, lib/, cyrius.lock** — pin `6.7.9`, `[deps.hisab]` tag `3.4.0`. 68 files
  changed, none new. 113 files byte-match the 6.7.9 snapshot and `lib/hisab.cyr` matches
  the 3.4.0 tag. The lock holds hisab `a07be4e`, sakshi `b22fcda` and trailer `cyrius 6.7.9`.
- **`cyrius tests` is deprecated** and goes in the next cyrius release. CLAUDE.md and
  CONTRIBUTING now use `cyrius test tests/`, which gives the same count.
- **`tests/prakash.bcyr`** now includes `wave_fabry_perot` and has two rows for it.
- **Binary size:** `src/main.cyr` 3,366,656 → 3,701,432 B (+10%). hisab's bundle went
  2.10 → 2.64 MB.
- **Roadmap:** 2.11.0 was pinned to 3×3 polarization ray tracing. It moves to 2.12.0 and
  the rest of the plan moves up one, in the same order, to the CIE 2006 observer at 2.18.0.

### Not exposed — checked rather than assumed
- **6.7.9's approved behaviour changes** — pointer steps, `&q` of a `*P`, method results,
  generics at f64, unary on a constant. `src/` has no `*T`, generic, method, `const` or
  enum operand of those shapes, and nothing refused them.
- **6.7.x's new keywords** (`const`, `bool`, `true`, `false`, `loop`, `do`) collide with
  no identifier.
- **Sidecars** — `cyrius distlib` still derives `bayan` and `sandhi bayan`, so
  `scripts/sync-deps-sidecar.sh` stays. The bundle with those leaves alone is still
  refused, and `check-consumer-link.sh` passes on the script's output.
- **The cyrius ≥ 6.6.13 floor** for the JSON surface is unchanged: the consumer gate
  passes at 6.6.13 with that snapshot's own `lib/`.
- **`cyrius lint` still exits 0 with warnings at 6.7.9** — re-verified.

### Performance
Same binary, old body beside new, old run again after it as the control:

| Call | Before | After |
|---|---|---|
| `interference_pattern` 16×16, paths ~1 m | ~1,000 µs | **~112 µs** |
| `interference_pattern` 16×16, paths ~1 cm | ~120 µs | **~107 µs** |
| `fabry_perot_transmittance`, 0.2 m cavity | ~640 ns | **~66 ns** |
| `fabry_perot_transmittance`, 1 mm etalon | ~93 ns | ~88 ns |

- **Whole suite, both trees interleaved five rounds, per-row minimum:**
  `wave/interference_pattern_16x16` 915,206 → 109,773 ns (**−88%**).
  `wave/fabry_perot_long_cavity` 68 ns and `wave/fabry_perot_etalon` 87 ns are new rows.
- **No speed claim for the toolchain.** Median +2.56%, and no other row over 100 ns moves
  past ±8%. Two rounds with 6.6.20 first read +6.18% and three with 6.7.9 first +0.00%,
  so that is run order. ⚠ The host stayed loaded (load average 6–15).
- ⚠ **Do not compare this release's CSV rows across time.** `bench-history.csv`'s 04:15:54Z
  run reads a median +22% against 03:43:46Z, and both are identical 6.6.20 code. The
  interleaved figures above are the measurement.

## [2.10.1] - 2026-11-01 — cyrius 6.6.20, hisab 3.3.7, and what fourteen toolchain releases moved

Toolchain **6.6.6 → 6.6.20**, hisab **3.2.1 → 3.3.7** (its 6.6.20 release; 3.4.x pins
cyrius 6.7.x), sakshi **2.5.2 → 2.5.7**, and from the 6.6.20 stdlib snapshot ganita
**1.2.6 → 1.2.14**, bayan **1.5.6 → 1.5.12**, sandhi **1.9.17 → 1.10.8**, sigil
**3.12.18 → 3.13.10**. No prakash API or formula changes, but the toolchain moves some
results, closes three latent defects and has a real cost. All of it is measured below.

Suite **9605 → 9622 assertions across 35 suites**, 0 failed; `cyrius audit` exits 0;
`deps --verify` 114/114; `#must_use` 500, 0 lost. Benchmarks 166. Reference coverage
**498/498** (6.6.11 stopped counting `main`, so the total reads one lower).

### Fixed — by the toolchain, and pinned here
Each pin below fails when run on the 6.6.6 tree.
- **`sin`/`cos` were badly wrong near multiples of π.** x87 `fsin` reduces against a
  66-bit π. Against exact rational arithmetic, over 39,999 points x = (7k + 1)π up to
  8.8e5, it was up to **44% wrong relative** (2.4e15 ulp): sin(58654π) read 7.8e-16 where
  the truth is 5.437e-16. 6.6.9's software sin/cos are within **0.5 ulp** there and
  closer at all 39,999 points. This reached every resonant formula: Fabry-Perot
  transmittance moved by up to 2.2e-11, and the new value is the right one.
- **`num_modes` reported 1 mode for a hugely multimode fibre.** From V ≈ 2³², V²/2
  overflows i64. Old `f64_to` returned `i64::MIN`, `n < 1` took that for "no modes", and
  V = 2³³ gave 1. 6.6.8's `f64_to` saturates, so it now gives `i64::MAX`.
- **A finite double now survives `to_json`/`from_json` bit-exactly.** bayan 1.5.7's
  decoder is correctly rounded, closing prakash's 2.5.0 filing: **0 mismatches in
  299,763** seeded doubles, against 6 on 2.10.0's bayan. `tests/hardening.tcyr`'s pin
  was written to fail on this fix; it did, and it now holds the right bits. The caveat
  in `src/serialize.cyr`'s header is gone.
- **`point_source_new` had no test.** `cyrius coverage` counted a comment's mention of
  the name as a reference until 6.6.8. It now has five assertions.

### Changed — what a consumer sees
A consumer compiles the bundle against its **own** stdlib, so none of this reaches it
before its own pin moves. See `docs/guides/upgrading.md`.
- **`f64_neg(+0)` is −0** from 6.6.8, and `x == 0` is a bit compare, so a function that
  negates a zero can now return `0x8000000000000000`. Seen from `doe_lens_phase`,
  `fiber_dispersion`, the Seidel and wavefront coefficients and on-axis beam phases.
  Compare with `f64_eq` or `(x & _PRK_ABS) == 0`. Four assertions pinned the sign of an
  incidental zero and now compare values, which still fails for a NaN or any residue.
- **Result bits move, within rounding.** One program under both toolchains, over
  87,440 samples of 54 public results: 2.2% moved, **0 NaN flips, 0 sign flips**.
  - Bit-identical in this sample: Planck, CCT, CIE CMFs, SPD→XYZ, `wavelength_to_rgb`,
    Sellmeier, fibre dispersion, beam radius, the HG field, GGX, Beckmann, Cook-Torrance.
  - ≤ 5e-15 relative: `fresnel_*_complex`, thin films, `pow`-based rows (raw `pow` itself
    moved up to 26 ulp; ganita 1.2.8 now sends it through `e_pow`, within 1 ulp).
  - Larger, all near a zero of the sine: double slit 5.7e-14, multilayer 3.2e-14, single
    slit 2.3e-14, Airy 1.1e-14, unpolarized Fresnel 1.0e-14, Fabry-Perot 2.2e-11.
- **FFT-backed patterns** are bit-identical to n = 128. hisab 3.3.7 reseeds every 64th
  twiddle, so from n = 256 they move, by at most **3.4e-14 of peak** at n = 1024. The
  twiddles themselves improve: error at n = 65536 goes 6.8e-13 → 2.2e-15.
  `tests/hisab_interop.tcyr` pins n = 4096.
- ⚠ **New floor: the JSON surface needs bayan ≥ 1.5.10, so cyrius ≥ 6.6.13.** The eight
  `bayan_json_v_obj_get` calls moved to `_by_cstr` (the old name forwards to it and warns
  at every consumer's build). `scripts/check-consumer-link.sh` passes in full at 6.6.13
  with that snapshot's own `lib/` and fails at 6.6.12. Below the floor the bundle still
  links and runs ranga's surface, with a second undefined-function warning.
- **`dist/` bundles open with a `# Requires` include block** (6.6.18): `lib/bayan.cyr`
  for core, plus `lib/sandhi.cyr` for ai. It is include-once and harmless, but it does not
  make the bundle self-sufficient. See *Sidecars* below.
- **Binary size:** `src/main.cyr` 2,752,552 → 3,366,656 B (+22%). hisab's bundle went
  1.12 → 2.10 MB, and unreachable functions are 2.16 MB of the result.

### Sidecars — the override stays, for a new reason
`cyrius distlib` no longer gets the inverted layout backwards. Since 6.6.18 a sidecar is
what a compile-verify proves, and it reports `dist/prakash.deps` = `bayan` and
`dist/prakash-ai.deps` = `sandhi bayan`, **"compile-verified"**. That is false for the
hisab-free consumer the README promises: the verify runs with the named deps in scope, so
hisab's own requires block supplies `math` and `ganita`, and `[deps.sakshi]` supplies
sakshi. The bundle with those leaves alone is 798 errors, and
`scripts/check-consumer-link.sh` fails on the generated sidecar. With `[deps.hisab]` removed
from a scratch manifest, the same generator derives 10 leaves and warns on `num_fft`.
`scripts/sync-deps-sidecar.sh` therefore keeps writing 19 / 28 leaves, and its header, CI's
comment, `CLAUDE.md` and `overview.md` now say why. ⚠ `cyrius distlib --check` reads STALE
after that script by design; CI runs distlib, the script and `git diff dist/` instead.

### Changed — vendoring
- **cyrius.cyml, lib/, cyrius.lock** — pin `6.6.20`, `[deps.hisab]` tag `3.3.7`. 97 files
  changed and **2 are new: `lib/poison.cyr` and `lib/tls_hostid.cyr` must be `git add`ed**,
  because the lock already hashes them. 113 files byte-match the 6.6.20 snapshot, and
  `lib/hisab.cyr` matches the 3.3.7 tag. The lock holds hisab `fe33c40`, sakshi `716182d`
  and trailer `cyrius 6.6.20`.
- ⚠ **The re-vendoring sequence changed.** After a pin move, `deps` then `lib sync --full`
  refuses (29 rows record the old pin). The sequence is `deps` → `lib sync --full
  --relock` → `deps` → `deps --verify`. `deps` also keeps the old commit rows alongside the
  new ones while `--verify` reads 114/114, so delete `cyrius.lock` and re-run `deps`.
- **tests/serialize.tcyr** — 12 `streq(str_data(x), ...)` became `str_eq_cstr`: a Str is
  not NUL-terminated at its length, and 6.6.13 warns on it.
- **Comments** that stated the old semantics as fact are corrected, in `src/error.cyr`,
  `src/spectral_core.cyr`, `src/wave_beam.cyr`, `src/wave_doe.cyr` and
  `src/wave_diffraction.cyr`, including `wave_beam`'s "f64_neg is 0 - x, so every zero
  phase is +0". The `_prk_sin` guard stays: past 2⁶³ the argument no longer identifies a
  phase, whatever the reduction does.

### Not exposed — checked rather than assumed
- **−0 reaching a decision.** Every one of the 186 `f64_neg` sites was instrumented, and
  46 receive +0 across the suite. With old semantics restored, exactly the 4 −0 failures
  clear and nothing else moves. A taint scan over all sites found 5 paths into a divisor,
  none into a raw compare, sign mask or `atan2`, and each of the 5 is guarded or lands
  outside its accepted range either way.
- **`f64_to`** — the other 9 of 10 sites are range-guarded. `_r_sat_u8` and `spd_at` catch
  a NaN either way, and `_prk_is_odd_int` bounds |v| below 2⁵³.
- **`_prk_pow` and `_prk_exp`** — raw `ganita_f64_pow` was compared with the shim over all
  256 rows of the C99 special values: no value differs, and the 27 rows that differ are
  NaN sign only (ganita answers `0xFFF8…`, the shim the operand's NaN, as Rust does). The
  `pow(2, 0.5)` 1-ulp row stands. Both tables in `src/error.cyr` are re-measured.
- **Bare float literals, float-builtin operands, `*T` steps, by-value structs** —
  `src/` has none of the shapes 6.6.8, 6.6.10, 6.6.16 or 6.6.17 changed.
- **`bayan_json_parse`'s 1.5.10 change** — prakash uses only the `bayan_json_v_*` tree API.
- **`cyrius lint` still exits 0 with warnings at 6.6.20** — re-verified: rc 0 on a file
  producing two `warn` lines. CONTRIBUTING's stdout grep stays load-bearing.

### Performance
Two real costs, both bought accuracy, and one of them avoidable (filed as 2.10.2):

| Call | 6.6.6 | 6.6.20 |
|---|---|---|
| `sin`, \|x\| < 2²⁰·π/2 ≈ 1.65e6 | 47–50 ns | 41–51 ns |
| `sin`, \|x\| above that (full Payne-Hanek reduction) | 51–55 ns | **525–673 ns** |
| `ganita_f64_pow` | 100 ns | **198 ns** |

- **Large phases:** `wave/interference_pattern_16x16` 97,963 → 889,301 ns (**+808%**),
  because k·r ≈ 1e7 at visible wavelengths.
- **`pow` rows gain ~100 ns per call:** `pbr/sheen_charlie` 146 → 260 ns,
  `spectral/linear_to_srgb_gamma` 125 → 215 ns, `atmosphere/air_mass` 171 → 273 ns,
  `spectral/xyz_to_srgb` 476 → 798 ns (three calls).
- **No other speed claim.** 166 rows, median **+1.08%**. Atmosphere and colour composites
  of those `pow` rows rise with them. A dozen `sin`-heavy rows read 10–30% faster, and
  `pbr/sample_ggx` and `wave/mueller_retarder` 12–15% slower, but one run on this host
  spreads that far, so neither is claimed. Both runs sit in `bench-history.csv` against
  commit `dcbf2e5` (the tree was uncommitted): **03:12:05Z** is 6.6.6, **03:43:46Z** is
  6.6.20, floors 1,210 ns and 1,377 ns.

## [2.10.0] - 2026-09-23 — absorbing thin films and fiber dispersion

Closes the 2.10.0 roadmap row and the last two gaps that
`docs/research/physics-completeness-audit.md` recorded as open:
- a complex-index transfer matrix for absorbing layers and substrates;
- fiber chromatic dispersion: material, waveguide and total. The pin is fused
  silica's zero at 1.2727539 µm.

Suite **9161 → 9605 assertions across 35 suites**, 0 failed; `cyrius audit`
exits 0; `#must_use` 491 → **500**, 0 lost. Benchmarks 159 → **166**.

### Added — absorbing multilayers (`wave_diffraction`)
- **`multilayer_rta`** returns R, T and A for s and p, and their means, into an
  `AbsorbingFilmResult` the caller owns. It is safe to reuse one buffer across a
  spectral sweep; the allocator never frees.
- **Layers** are (n, k, d) triples at a 24-byte stride, with ñ = n + ik. This is a
  new entry point: `multilayer_rt`'s (n, d) buffer could not admit k.
- **Substrate:** it may absorb, and T is then the flux crossing into it, following
  Macleod's and Byrnes' convention. A is what the layers absorb.
- **Method:** Abelès characteristic matrices on the admittance vector. Because
  cos δ and sin δ/q are even in q, layers need no propagating/evanescent branch and
  have no grazing singularity. Each layer is scaled by e^{−|Im δ|} and the vector
  rescaled by exact powers of 2²⁵⁶, so opaque layers underflow T to 0 instead of
  overflowing. 10 µm of gold transmits 1.87e−249, 1 mm transmits 0, and an
  800-layer mirror transmits 8.7e−178.
- **Refusals:**
  - a coherent layer phase past 2⁴² rad;
  - an absorbing incident medium;
  - gain (k < 0);
  - |θ| ≥ π/2;
  - n or k outside [0, 2¹⁰⁰], or max(n, k) < 2⁻¹⁰⁰.
- **A** is summed from the flux each absorbing layer removes, so a lossless stack
  returns A = 0 exactly.
- **Accuracy:**
  - A is accurate to a few 1e−16 of the incident power per absorbing layer, not
    relative to itself.
  - R and T carry a few ulps per layer. T through a strongly attenuating stack
    carries up to ~8e−16·Σ Im δ relative error, the conditioning of its own
    exponent.

### Added — dispersion and fibers (`ray_dispersion`, `ray_fiber`)
- **`sellmeier_dn_dlambda`, `sellmeier_d2n_dlambda2`, `sellmeier_group_index`:**
  analytic, and NaN at a resonance or in the n² < 1 region that `sellmeier_n_at`
  clamps.
- **`fiber_material_dispersion`:** D = −(λ/c) n″ in ps/(nm·km). Fused silica is
  +21.912 at 1.55 µm.
- **`fiber_lp01_b`:** b(V) of the LP01 mode, from the exact weak-guidance
  eigenvalue equation rather than the Rudolph–Neumann fit.
- **`fiber_waveguide_factor`:** V d²(Vb)/dV², by implicit differentiation of that
  equation. It gives 1.34557, 0.462258 and 0.195086 at V = 1, 2 and 2.4, and crosses
  zero just above V = 3.
- **`fiber_waveguide_dispersion`:** Gloge's and Keiser's textbook D_w. It takes
  the cladding's Sellmeier set, as the other dispersion functions do.
- **`fiber_dispersion`:** total D of a step-index fibre, a Sellmeier cladding plus a
  constant Δ, through n_eff″. It keeps the terms D_m + D_w drops.
- **Weak guidance:** the fibre model is the scalar LP01 mode. Against the exact
  vector mode it is off by ~Δ²: 0.2% of D at Δ = 0.36%, and 11% at Δ = 1% with
  a = 2 µm. The docs say so.
- **LP01 domain:** V ≤ 2⁴⁸.
- **`fiber_zero_dispersion_wavelength`:** Illinois false position with a bisection
  backstop. It needs strictly opposite, nonzero D at the ends.
  - Δ = 0 gives the material zero.
  - An SMF-like fibre (Δ = 0.36%, a = 4.1 µm) puts it at 1.29680 µm.

### Changed
- `src/ray_fiber.cyr` now requires `src/ray_dispersion.cyr`, which the dispersion
  functions call. A program that includes the modules one by one must include it
  first; both bundles already list it first.

### Fixed during the release's verification (never shipped)
Round 1 ran five reviews: literature, an independent reference sweep, robustness,
mutation and API. The reference reviewer was stopped for machine load after its
mpmath pool ran 20 minutes. 35 findings were confirmed and 3 rejected. Every fix has
a test that fails on the first cut.
- **T and A drifted through long absorbing stacks.** Σ Im δ was summed into one
  exponent and restored at the end.
  - Effect: 200 metal/dielectric periods lost 1.3e−12 of T, and a lossless
    1600-layer stack reported A = −5.6e−12.
  - Fix: the substrate flux is now carried in the scaled frame, multiplied by the
    same e^{−2 Im δ} each layer's matrix was built from, with exact 2⁵¹² steps.
  - Result: 3e−14 relative T error through the 200 periods, the conditioning limit.
- **Extreme index magnitudes returned wrong answers as success.** Squares left the
  double range. For example, n₀ = 1e−161 on 1.3e−161 gave R_s 9.9% high. Every
  |ñ| is now bounded to [2⁻¹⁰⁰, 2¹⁰¹].
- **Near-grazing incidence:** x87 fcos is 2e−21 off near π/2, which put R_p 2.7e−6
  off on a 1e15 substrate. cos θ₀ is now sin(π/2 − |θ|) with π/2 split exactly.
- **LP01 at the extremes returned NaN as success.**
  - The j01 constant was the double 1.2e−16 ABOVE J0's zero, so V > 3e16 converged
    onto the pole.
  - V ≥ 2⁵¹² overflowed V².
  - V < 1.6e−162 computed b = 0/0.
  - Fix: the bound is now the double below j01, V ≤ 2⁴⁸, and W² = 0 gives b = 0.
- **The zero finder returned non-roots.**
  - It accepted an endpoint where D had underflowed to 0: 1e60 µm came back as the
    zero.
  - NaN counted as a sign change.
  - 200 unconverged steps still reported success.
  - Fix: it now needs strictly opposite nonzero signs and refuses non-convergence.
- **Sellmeier derivatives:**
  - (λ² − C)³ overflowed past 2.4e51 µm and flipped D's sign; the forms no longer
    cube.
  - The n² < 1 test missed a region where 1 + χ rounds to 1 (silica below 6e−10 µm);
    χ is now tested on its own.
  - An infinite coefficient gave NaN as success through fiber_dispersion's Δ = 0
    path.
- **`fiber_waveguide_dispersion` took an index while its siblings take a Sellmeier
  set.** A set passed by mistake read as a subnormal "index" and returned 0 as
  success.
- **Δ = −0.0** was refused where +0 is the bulk glass.
- **Doc errors:**
  - anomalous dispersion was described backwards;
  - the small-V asymptote is 1.44 e^(−2/V²), not e^(−1/V²);
  - b(2.405) is 0.5312608, not 0.5307;
  - the D_m + D_w gap of −0.048 ps/(nm·km) was attributed wholly to the cross term.
    It is +0.085 cross term, −0.123 prefactor (Keiser's n₂ where the expansion has
    Agrawal's N_g²/n₂) and −0.010 second order.
- **Test gaps closed:**
  - t_avg;
  - the upward rescaling, which no test reached (round 2 found the new case ran
    through it without detecting a deleted loop; see below);
  - the series coefficients, via A pins on a 1 nm film;
  - negative real parts;
  - the pole guard band;
  - the U/s branch switch at V = 2.28344;
  - large V (500 and 1e4);
  - wide zero brackets;
  - every refusal whose deletion no test saw.

- **Round 2** re-ran the reference sweep, the robustness hunt, and mutation of the
  round-1 fixes, and re-checked every numeric claim. The machine load was capped
  this time. 31 findings were confirmed and none rejected.
  - **A was formed as w·Re(BC*) − T, so every error in T landed on A.** A lossless
    1600-layer stack reported A = −9e−14 as success. A is now summed from the flux
    each absorbing layer removes, carried and rescaled with the vector, so
    lossless stacks return exactly 0. The accuracy comments now give the measured
    growth instead of "1e−16".
  - **A substrate index-matched to the incident medium near grazing returned R = 1,
    T = 0.** n² − β² rounded to 0 where it equals (n₀ cos θ₀)². q² is now formed
    as (n − n₀)(n + n₀) + (n₀ cos θ₀)² − k², exact for matched media.
  - **λ² underflowing to 0** (below 1.6e−162 µm) made χ a true +0 that passed the
    n² < 1 test. It is refused.
  - **Wrong or stale statements:**
    - "D(1e60) underflows to 0": D(1e60) is resolved as −5.08e−175, and 1e100 is
      where it underflows;
    - the 7.7e−14 T accuracy figure;
    - 61 → 60 continued-fraction levels;
    - "checked to 17 digits" (the formulas are; the double implementation is
      within 3e−15);
    - two test labels;
    - the index-bound wording;
    - a header comment describing the first cut.
  - **Test gaps closed:**
    - both upward rescalings (400- and 1600-layer Drude stacks);
    - the absorbed flux through rescaling in both directions (an absorber behind
      a Drude stack and behind a 400-pair mirror, at 260 digits);
    - 6.5 µm gold, where A needs the flux exponent;
    - negative grazing angles and the grazing threshold at π/2 − 1e−10;
    - each index bound on its own;
    - exactly-zero bracket ends from both sides, a falling zero, and 63- and
      160-decade brackets;
    - V = 2^37 at 70 digits and b(2.405);
    - every finiteness refusal in the Sellmeier core and the fibre functions,
      each with an input nothing earlier refuses;
    - water's clamped index through the waveguide dispersion;
    - vacuum (all B = 0), which is accepted.
  - **Mutation of the round-2 fixes:** every one is killed, except the zero
    finder's bisection backstop. Illinois converges within the step cap on every
    tested bracket, so the backstop never runs.
### Tests
- **tests/wave_diffraction.tcyr** (269 new):
  - Pinned against an independent 50-digit implementation of the other TMM
    formalism, Byrnes' interface/propagation matrices. That implementation agrees
    with Byrnes' published `tmm` package to 8e−16.
  - Cases: bare and 20 nm gold, a-Si-like film, a 5-layer mixed stack, an oxide
    on silicon, a thick weak absorber, k = 1e−9, Kretschmann SPR (the R_p dip at
    42.806°), opaque gold and a 400-pair mirror.
  - Cross-checks: pinned against `multilayer_rt` for lossless stacks, including
    frustrated TIR, and against `fresnel_*_complex` for bare substrates.
  - Invariants: zero thickness and ±θ bit for bit, unit scaling, a layer and a
    substrate at exactly critical, every refusal, and the 2⁴² guard from both
    sides.
- **tests/ray_fiber.tcyr** (131 new):
  - Material D, the silica and BK7 zeros, b(V) and V(Vb)″ at nine V, Gloge D_w and
    the total D, all against 45–60-digit mpmath. The references are computed by
    bisection plus Illinois on mpmath's own J and K, and by numerical
    differentiation of that root, not by the library's implicit formulas.
  - The literature fits within their quoted accuracy, the D_m + D_w split, and the
    refusals.
- **tests/ray_dispersion.tcyr** (44 new): the Sellmeier derivatives and
  group index for silica, BK7 and diamond, against mpmath differentiation and
  against differences of `sellmeier_n_at`, plus the NaN refusals.

### Performance (new benchmarks)
- `film/multilayer_rta_3` 1.45 µs. That is the complex-index TMM on `multilayer_rt`'s own
  3-layer stack; `wave/multilayer_rt` itself takes 0.98 µs.
- `film/multilayer_rta_gold` 702 ns (20 nm gold, 45°).
- `fiber/sellmeier_group_index` 111 ns, `fiber/material_dispersion` 128 ns.
- `fiber/lp01_b` 6.5 µs: the Bessel-ratio root, about 5 Newton steps at V = 2.
- `fiber/dispersion_smf` 5.8 µs: the mode solve plus the chain rule.
- `fiber/zero_dispersion_material` 2.1 µs: silica's material zero on [1, 2] µm.

## [2.9.0] - 2026-09-23 — diffractive optics

Closes the 2.9.0 roadmap row: blazed-grating and multilevel-kinoform scalar
efficiencies, the diffractive lens and its negative Abbe number, binary and Dammann
gratings, and volume holograms by Kogelnik's coupled-wave theory. Suite
**8826 → 9161 assertions across 35 suites**, 0 failed; `cyrius audit` exits 0;
`#must_use` 475 → **491**, 0 lost. Benchmarks 155 → **159**.

### Added — `wave_doe` (new module)
Not a port, so nothing is checked against itself. Every efficiency is pinned to an
exact Fourier integral of its profile, and every hologram to Kogelnik's coupled-wave
EQUATIONS integrated numerically.
- **The grating equation** — `grating_order_angle` (oblique incidence between any two
  media; an evanescent order is `PK_ERR_INVALID_ANGLE`) and `grating_order_count` (the
  propagating orders, grazing ones included).
- **Scalar efficiencies of thin gratings:**
  - `doe_blazed_efficiency`, sinc²(α − m), with `doe_phase_depth` for the
    off-design depth of a dispersive blaze;
  - `doe_multilevel_efficiency`, the N-level staircase: 40.5, 81.1, 95.0 and 98.7%
    for N = 2, 4, 8 and 16;
  - `doe_binary_phase_efficiency` and `doe_binary_amplitude_efficiency`;
  - `doe_dammann_efficiency`, for a Dammann grating given its transitions.

  sin πx is reduced exactly, so dark orders are exactly 0.
- **The diffractive lens:**
  - `doe_lens_phase`, exact and free of cancellation at small r;
  - `doe_lens_zone_radius`;
  - `doe_lens_focal_length`, f ∝ 1/(mλ);
  - `doe_abbe_number`: −3.4534 for d, F, C;
  - `doe_hybrid_achromat`, the refractive/diffractive power split, with the
    diffractive surface carrying about 5% alongside a crown.
- **Volume holograms** — `VolumeGrating` / `volume_grating_new`, `hologram_bragg_angle`,
  `hologram_q_factor` (Klein's Q) and `hologram_efficiency`. That last one is
  Kogelnik's lossless two-wave result, TE and TM. The diffracted wave's obliquity
  decides between transmission, sin²w·ν²/w², and reflection, ν²/(ν² + (s/sinh s)²),
  including past |ξ| = ν. Both are written in forms that keep their bits where the
  textbook expressions cancel.

### Fixed during the release's verification (never shipped)
Round 1 was a literature audit (including Kogelnik 1969 in full), an independent
mpmath reference sweep, a robustness hunt, mutation testing and an API review. It
confirmed 38 findings against the first cut. Every fix has a test that fails on the
first cut.
- **Only one order of a volume grating was computed.** It was always σ = ρ − K. The
  same fringes written with slant φ + π, and the mirror incidence −θ_B, returned
  6e-6 and 8e-4 where the physics gives 0.61 and 0.80, as success. The order nearer
  Bragg is now taken: K and −K are the same grating.
- **The Bragg angle could point out of the slab.** φ − acos(λ/2nΛ) came back with
  cos θ < 0 for a negative slant, as success. It is now the entering root nearest the
  normal, and θ_B(−φ) = −θ_B(φ).
- **The TM coupling was taken at the incidence angle.** Kogelnik's factor is the
  exact r·s (his eqs. 78–90). The difference is 0.4% of η at 4 mrad of detuning. The
  first cut's ODE reference had copied the same approximation, so it could not see it.
- **A transmission grating designed for 100% returned η = 1 + 2⁻⁵²,** and grazing
  geometry returned rounding noise or η = 1.0 as success. Now η = ((ν/w) sin w)² ≤ 1.
  Grazing incidence, a c_S at rounding level, and a phase with no fractional bits left
  are refused as `PK_ERR_INVALID_ANGLE`.
- **Scalar efficiencies lost relative accuracy.**
  - Forming fl(α − m) before sin π(·) put a weak blaze's orders 5.75e-11 off, and a
    staircase within 2 ulp of design up to 78% off.
  - The binary zero order cancelled near dark.
  - α or m past 2⁵³ returned made-up O(1) values (Parseval ×4 at α = 1e300).
  - A Dirichlet factor passed 1 by 2 ulp.

  Each is now formed exactly or refused.
- **Evanescent orders are `PK_ERR_TIR`,** as `ray_snell` reports order 0, rather than
  `PK_ERR_INVALID_ANGLE`.
- **Overflow and domain guards:** the hybrid achromat, the phase depth, the focal
  length, the slant (|φ| ≤ 2π), and the documented order-count range.
- **Round 2 fixes** (the round-1 rework, re-verified):
  - The new resolution guard missed the reflection passband: a grazing diffracted wave
    in a weak grating returned tanh²ν up to 4e4× off. It also linearised ξ's
    uncertainty, so a computed ξ near 0 hid an unresolved one. Now:
    - the band has its own guard, on η's propagated error and on the band edge;
    - ξ's uncertainty is bounded non-linearly;
    - the guards are NaN-safe and measured against max(w, 1) at 2⁻¹¹;
    - θ past 2π is a unit error.
  - The binary zero order's cancellation-free form reached 1 + 2 ulp at duty 0 and 1.
  - Large orders lost relative accuracy: m/N and N·k were rounded. Both are now reduced
    modulo N in integer arithmetic.
  - cos π(½ − 2⁻⁵⁴) returned 0.
  - Bragg-angle ties now go to the side K points to, the sign of sin φ, so
    θ_B(−φ) = −θ_B(φ) holds everywhere. The same K gives the same angle whether written
    as φ or φ ± 2π.
  - An overflowing m·λ was reported as TIR for an order that propagates.
  - The lens formulas no longer form r².
### Tests — tests/wave_doe.tcyr, 335 assertions (new)
- Efficiencies against mpmath's exact piecewise Fourier integrals of each profile, at
  the same doubles:
  - blazed;
  - staircase (N = 2…16 and off design);
  - binary phase and amplitude;
  - Dammann designs solved in mpmath (1×3 66.4% and 1×5 77.4%, matching the published
    values; 1×7).

  Parseval sums to 1, and the 2^20-level limit matches the blaze.
- Kogelnik against the coupled-wave ODEs (mpmath Taylor solver; reflection as a
  two-point boundary problem): transmission at and off Bragg, TE and TM, slanted and
  unslanted; reflection at Bragg (tanh²ν), detuned and out of band, slanted TM; the
  TM null for orthogonal waves.
- The lens: exact vs paraxial phase, the phase at every zone boundary, focal-length
  scaling, the Abbe number, and the achromat condition.
- Every verification finding's regression test: the mirror and ±K symmetries, weak
  gratings and dark orders to 1e-13 relative, grazing and unresolved phases refused,
  the guards' thresholds pinned from both sides, and every documented refusal with its
  code. Mutation: every round-2 fix is killed by a test except three guards whose
  refusals other checks already make. Those are the two complementary band guards
  (killed together) and the σ = 0 and finiteness checks behind the NaN-safe
  comparisons.

### Performance (new benchmarks)
- `doe/multilevel_efficiency` 218 ns, `doe/dammann_order` 199 ns (three transitions),
  `doe/kogelnik_efficiency` 259 ns (slanted transmission), `doe/kogelnik_reflection`
  253 ns (the in-band sinh branch, TM).

## [2.8.0] - 2026-09-23 — gradient-index (GRIN) ray tracing

Closes the 2.8.0 roadmap row: ray tracing through a continuously varying index —
radial (SELFOC), axial and spherical (Luneburg, Maxwell fish-eye) — by RK4 on the ray
equation (Sharma, Kumar & Ghatak 1982), pinned against the SELFOC pitch and the
Luneburg lens's perfect focus. Two rounds of adversarial verification. Suite
**8305 → 8826 assertions across 34 suites**, 0 failed; `cyrius audit` exits 0;
`#must_use` 464 → **475**, 0 lost. Benchmarks 152 → **155**.

### Added — `ray_grin` (new module)
Not a port (the Rust crate had no GRIN), so nothing here is checked against itself:
every trajectory is pinned to a closed form or to mpmath's Taylor-series ODE solver.
- **Profiles** — `grin_selfoc(n0, g, h4, h6)` in the SELFOC manufacturer's form
  n² = n₀²[1 − (gr)² + h₄(gr)⁴ + h₆(gr)⁶]; `grin_sech(n0, g)` (n₀ sech gr, whose
  meridional rays are all exactly periodic); `grin_polynomial` (the "gradient 3"
  radial + axial polynomial — axial GRIN is its z terms); `grin_luneburg(n_s, R, cz)`;
  `grin_maxwell_fisheye(n0, R, cz)`. `GrinProfile` with tags `GRIN_*`;
  `grin_index`, `grin_gradient`.
- **The integrator** — Sharma's Runge-Kutta-Nyström in t = ∫ds/n, fourth order with
  three index evaluations per step, carrying the optical path by a Hermite rule of
  the same order at no extra cost. `step` is the arc length of every step. A trace
  lands EXACTLY on its boundary: the crossing step is re-taken at the length Newton
  finds.
- **Traces** — `grin_trace_to_plane` and `grin_trace_to_sphere` (a ray inside the
  medium), `grin_rod_trace` (flat faces, refraction in and out, the gap before the
  front face in the optical path, and the rod's RADIUS: a ray that reaches the wall
  anywhere inside is vignetted) and `grin_ball_trace` (a sphere, refraction in and
  out — the Luneburg lens as a lens). Each returns a `TraceRay` and the optical path,
  and allocates nothing else. A ray that approaches a plane and turns back in the
  gradient (a mirage) is `PK_ERR_TIR`.
- **SELFOC paraxial optics** — `grin_selfoc_pitch` (2π/g) and `grin_selfoc_abcd`
  (height, real slope — the convention `beam_abcd` takes, so a Gaussian beam goes
  through a GRIN rod with 2.6.0's `wave_beam`).

### Fixed during the release's verification (never shipped)
Round 1 was a literature audit, an independent mpmath tracer over randomised rays, a
robustness fuzz (80,000 calls), mutation testing and an API review. It confirmed
46 findings against the first cut. Round 2 re-ran the same harnesses on the reworked
code. Every fix has a test that fails on the first cut.
- **The step was not an arc length.** Δt was fixed at step/n(start), so a ray
  starting in low index took steps n_max/n_start times too long. There was no check
  on the result, so garbage came back as success. Examples:
  - a fish-eye traced from outside its core returned TIR for an on-axis ray, or an
    optical path 0.5% off at a fine step;
  - the fuzz found 218 successes with a NEGATIVE optical path;
  - a coarse SELFOC step returned n = 6.7e20 and an optical path of −2.5e69.

  Now Δt = min(step/n(start), step/n(here)). A step that isn't a step of a ray (T
  turning more than 0.5 rad, n² changing more than 2×, the path not growing, or a
  stage point with no index) is re-taken shorter. A trace whose |T| = n invariant
  drifted is refused.
- **A step longer than the path overshot the boundary.** Its stage points could leave
  the profile's domain, which gave INVALID_INDEX for a ray that stayed at g r < 0.06.
  For a sphere, the Newton landing on one huge step could "exit" at the ENTRY point
  as success. Steps are now clamped to just past the straight-line boundary estimate.
- **Error codes followed the budget, not the physics.** TIR ("it turned back") was
  reported for rays that never turned: a ray heading away, one parallel to the plane,
  or one in a homogeneous medium. The code for an unreachable plane flipped with
  max_steps. A mirage became INVALID_INDEX by 1e6 steps once its turned-back T
  overflowed. The suite's "n → 0 is INVALID_INDEX" assertion passed only through that
  overflow. Now:
  - TIR means the ray approached and turned;
  - a ray heading away in a profile with no axial gradient is refused at once;
  - a ray running head-on into n → 0 is refused, the same way at every budget;
  - a step too small to move the ray is refused at once (a subnormal step with 2^40
    steps would have spun for days).
- **Spheres far from the origin failed.** The landing tolerance ignored the centre's
  offset, so a ball more than ~2000 radii from z = 0 was refused. It now scales with
  R(R + |c|).
- **The ball-entry intersection cancelled.** Using b² − c₀ put a grazing ray from 1e5
  away 1.4e-4 off the focus, and a ray from 1e8 away 0.28 off, both as success. It now
  uses the perpendicular-distance discriminant (Haines et al., *Ray Tracing Gems* ch. 7).
  A start on the sphere is accepted; the first cut rejected a third of them on rounding.
- **The rod had no radius,** and its advice to "check the exit height" missed rays that
  hit the wall mid-rod. It now takes one.
- **`grin_selfoc_abcd` used the raw x87 sine**, returning A = gL for |gL| ≥ 2^63, and
  B = inf when n₀g underflowed, both as success. It now uses `_prk_sin`/`_prk_cos` and
  refuses non-finite entries.
- **Round 2 fixes** (the round-1 rework, re-verified):
  - The new rod wall check took the wrong root of the cubic's derivative, so it only
    ever looked at step ends, and a vignetted ray came back as transmitted.
  - A crossing between two step ends, such as a sphere left through a thin cap, was
    missed, and the ray was traced on as if it never left. It is now found from the
    same cubic.
  - The boundary clamp used the straight chord, which made rays skimming a sphere's
    rim 1000× slower. It now uses the step's own curvature.
  - A fish-eye orbit that never meets the plane "arrived" once max_steps let the
    integrator's precession carry it there. Fish-eye traces are now capped at one
    loop (2πn₀R of optical path).
  - A ray tangent to a ball (h = R) returned a different exit at every step. It is
    now a miss, like a tangent start on a sphere.
  - Half the rays from 1e7 radii away were refused, because the entry point's
    rounding read as "outside"; the entry is now snapped onto the sphere. The
    on-sphere tolerance was 10⁶× rounding; it now matches the run's own.
  - Constructors now also refuse products that leave the normal range (n₀g, n₀/R),
    and `grin_selfoc_abcd` refuses |gL| ≥ 2^53, where the double carries no phase.
  - A collapsed trace stops early instead of running its budget.
- **Smaller fixes:**
  - rod and ball traces leaked 144 B of scratch per call through `ray_refract_3d`, and
    reported an allocation failure as a bad argument; they now refract on the stack;
  - directions of scale 1e154 or 1e-162 were refused or lost bits;
  - constructors accepted n₀, g or R whose squares overflow (the index was then NaN
    everywhere);
  - z = −0.0 was "not on" the plane z = 0;
  - an unknown profile tag was evaluated as a fish-eye.

### Tests — tests/ray_grin.tcyr, 521 assertions (new)
- **Closed forms:**
  - skew rays in the parabolic-n² SELFOC (position, direction and optical path);
  - its exact pitch 2πβ/(n₀g), and the paraxial 2π/g;
  - sech meridional fans focusing on axis at a quarter pitch at every height, and
    sinh(gy) = C sin(gz);
  - the linear axial profile's y(z) and optical path;
  - the Luneburg lens focusing at c + Rd for every height and beam direction, leaving
    along −P/R, with equal optical paths R(1 + π/2) (Fermat), including from 1e5 and
    1e8 radii away and 1e4 radii off the origin;
  - the fish-eye imaging surface, interior and exterior points to their inversions,
    optical path n₀πR/2.
- **Refraction at real index steps:** homogeneous ball and rod lenses with
  n_in ≠ n ≠ n_after and R ≠ 1, and a Luneburg exiting into n = 1.5, all against
  40-digit vector Snell.
- **mpmath** (34-digit Taylor ODE solver) for SELFOC with h₄/h₆, an axial quadratic,
  a mixed radial + axial polynomial, a skew ray in the sech rod, and the review's
  sweep cases.
- **The method:**
  - error ratio 14–19 per step halving, for the ray and the optical path;
  - step-is-arc-length pinned exactly;
  - gradients against fourth-order finite differences;
  - the skew invariant, and Snell in the axial profile;
  - a 240-trace fuzz asserting that every success is a ray.
- **Rods:** the quarter-pitch sech rod's exact focus; paraxial and skew rays and a
  displaced rod against `grin_selfoc_abcd` in air and water; oblique entry; the wall
  (a peak between steps counts); total internal reflection at the back face. Every
  refusal, with its code.

### Performance (new benchmarks)
- `grin/index` 69 ns; `grin/selfoc_100_steps` 35.3 µs (a skew ray through a quarter
  pitch); `grin/luneburg_ball` 36.6 µs (entry, ~97 steps of arc 0.02, the landing,
  exit).
- The guards and arc-length steps are paid for here. The first cut ran these at
  25.5 µs and 18.0 µs, with a fixed Δt, no guards, and wrong answers at the edges.
  The guarded code started at 43.9 µs and 44.0 µs. Skipping the wall check for
  unbounded traces, reusing each step's optical path, and bounding the crossing
  estimate before solving it brought the same-binary A/B down 20% (45.3 → 35.9 µs and
  45.0 → 36.2 µs). The Luneburg's remaining 2× is mostly its ~40% more steps: `step`
  is now arc length in a core where n reaches √2.

## [2.7.0] - 2026-09-23 — aberrations → image quality

Closes the 2.7.0 roadmap row: the third-order wavefront from the Seidel sums, the
aberrated OTF/MTF by pupil autocorrelation (Zernike or Seidel, sagittal and
tangential), and a polychromatic OTF that sums complex OTFs, so it can show the
contrast reversal that `lens_mtf_polychromatic`'s real mean cannot. Suite
**8204 → 8305 assertions across 33 suites**, 0 failed; `cyrius audit` exits 0;
`#must_use` 461 → **464**, 0 lost. Benchmarks 151 → **152**.

### Added — lens
- **`WavefrontCoefficients` + `lens_wavefront_coefficients(seidel, h, H)`** —
  W₀₄₀, W₁₃₁, W₂₂₂, W₂₂₀, W₃₁₁ at marginal height h and Lagrange invariant H = hθ,
  in `optical_path_difference`'s sign: W₀₄₀ = −S_I/8, W₁₃₁ = +S_II/2,
  W₂₂₂ = −S_III/2, W₂₂₀ = −(S_III + S_IV)/4, W₃₁₁ = +S_V/2. ⚠ Against Welford the
  even-in-H terms flip and the odd ones do not: his W has the other overall sign and
  his H = n′u′η′ is negative for an image on +y. W₀₄₀ is pinned to the traced OPD of
  a real singlet at the pupil edge (0.2% at R = 400, the residual being thickness and
  fifth order), W₁₃₁ — signed — to the odd part of a traced tilted fan (0.982).
- **`lens_otf_zernike` / `lens_otf_seidel`** (Re/Im through out-pointers) and
  **`lens_mtf_zernike` / `lens_mtf_seidel`** (|OTF|, NaN on refusal) — the standard
  OTF (Goodman 6-25, ISO 9334) at normalised frequency v = ν/ν_c along x (sagittal)
  or y (tangential), by autocorrelating P = exp(ikW) over the exact two-pupil
  overlap with Gauss-Legendre in each direction. It converges exponentially once n
  resolves the phase, and **n is a minimum**: it is raised to 8 nodes per wave of a
  bound on max|W(a − v) − W(a + v)| (128 below v = 0.02), and a wavefront that would
  need more than 256 is **refused**, not approximated. At that density it measures
  ~1e-12 against independent quadrature.
- **`lens_otf_polychromatic`** — Σ wᵢ·OTFᵢ(νλᵢN)/Σ wᵢ over a Zernike or Seidel
  wavefront, complex. 0.9 µm of defocus at f/4, 200 cycles/mm over 450/550/650 nm:
  the blue OTF is reversed and the complex sum falls below the mean |OTF| — the old
  real-mean form's answer.

### Fixed during the release's verification (never shipped)
A literature audit, an FFT-of-the-PSF cross-check, mutation testing and a
robustness sweep of the first cut found five defects; each has a test that fails
on the first cut.
- **W₁₃₁ and W₃₁₁ had the wrong sign** — all five coefficients had been flipped
  against Welford, but his H is negative for an image on +y. The traced tilted fan
  gives W₁₃₁ > 0 for an undercorrected singlet with the field on +y; the first cut
  gave < 0.
- **The OTF was the complex conjugate** — it used Goodman's eq. 6-31 form
  W(a + v) − W(a − v), which drops a sign in H(f) = P(−λzf). An FFT of
  `psf_from_wavefront`'s PSF gives 0.17666 − 0.46963i for 0.5 waves of coma at
  v = 0.3; the first cut gave +0.46785i. The two sign errors cancelled end to end
  for coma, which is why neither was visible alone: a tilt pin (W₃₁₁y →
  MTF_dl·e^(−2πi·W₃₁₁·2v)) now fixes the convention independently.
- **A fixed node count failed silently**: an f/4 singlet's 18.5 waves of spherical
  at 550 nm came back at n = 64 as OTF(0.3) = −5.27e-3 (true +3.08e-4) with
  PK_ERR_NONE. Hence the raised minimum and the refusal above; the 256 cap is also
  the node buffer's size, and a mutant without it overwrites the stack.
- **`lens_otf_polychromatic` read a `seidel` flag of 2 as Zernike** — Seidel
  coefficients walked as a coefficient buffer (SIGSEGV or garbage). Now refused, as
  are N or ν = +inf and a non-finite weight.
- **A null `re_out`/`im_out` was stored through** (SIGSEGV) — all three OTF entry
  points now refuse it without writing.

### Tests — tests/lens_otf.tcyr, 101 assertions (new)
Values against scipy's dblquad (QUADPACK) over the same overlap (defocus, coma
sagittal and tangential, spherical, astigmatism) and numpy Gauss-Legendre at
n = 256–512 (the f/4 singlet), the closed-form diffraction-limited
MTF at v = 0.001…0.95, the tilt phase law, a Zernike re-expression of spherical and
y-coma (a second evaluation path through `wave_zernike`, which also pins its angle
convention to the Seidel y), wavelength scaling, convergence n = 64 vs 128 and odd n,
the f/4 singlet at n = 64 asked, the polychromatic complex sum (including partial
weights and the Zernike path), and every refusal. Mutation: all 11 mutants of the
review fixes are killed.

### Performance
- `lens/otf_seidel_64` (new; coma + defocus, tangential, v = 0.3, n = 64): 613 µs (500 iters, two runs 612.9 / 612.8 µs).
  Cost is n² wavefront pairs; the node-count bound adds one pass over the
  coefficients.

## [2.6.2] - 2026-09-23 — the 2.6.1 verification's remaining findings

The 28 findings the 2.6.1 verification confirmed, minus the one 2.6.1 already
shipped. No change for ordinary inputs: every output that moves was, in 2.6.1,
+inf, NaN or a fabricated value returned as success at the extremes of the double
range — each new value is checked against mpmath. A differential fuzz against 2.6.1
(3 seeds × 250k cases per function family) had 0 unexplained differences.
Suite **7863 → 8204 assertions across 32 suites**, 0 failed; `cyrius audit` exits 0;
`#must_use` 461, 0 lost. Benchmarks 151.

### Fixed — all pre-existing, all at the edges of the double range
- **`beam_coupling_efficiency` fabricated η** where π·w₁·w₂/λ falls below the normal
  range (w₁·w₂ underflowing, or a huge λ): the t term lost its bits — to 0 when the
  product flushed — and 4/ratio² came back as success whatever the curvatures
  (0.8667 for a pair whose true η is 8.8e-33). Those pairs now take the q form,
  η = 4·Im q₁·Im q₂/|q₁ − q₂*|², formed on scaled mantissas: 4,037 changed values in
  a 400k-pair fuzz, worst 3.3 ulps from mpmath, no error code changed. The same q
  form answers where 2.6.1's sum was +inf or NaN (identical beams now give exactly 1).
- **`gaussian_intensity` returned NaN, +inf or a false 0 as success** where the peak
  or 2P overflows, a subnormal power loses bits, or e^(−2t²) goes subnormal; it now
  forms the value exactly (≤ 3.25 ulps) and refuses a true overflow. The far tail
  where the intensity rounds to 0 keeps a fast early-out (r = 19w costs 112 → 292 ns,
  the one place the exact tail must run; elsewhere within 3%).
- **`beam_radius` / `beam_waist_radius` returned a fabricated 0** (then NaN fields
  and NaN coupling as success) where π·Im q overflows or λ·|q|² underflows; a split
  exponent path now gives the radius within 2.1 ulps.
- **HG/LG fields returned NaN as success** where k = 2π/λ or k·r² overflows; the
  curvature phase is re-formed as (r/w)²·Re q/Im q only where the direct phase was
  inf or NaN (within 4 ulps).
- LG fast-path gate moved from t² < 700 to t² < 708 (where e^(−t²) is still normal):
  the [700, 708) band is 1.7-2.5× faster and more accurate than 2.6.1.

### Tests
341 assertions added — pins for every mutant the 2.6.1 verification found surviving
(beam_abcd's general-path range refusals, B = 0 with A ≠ 1, the free-space dispatch's
d = 1 guard, the LG Dekker branch |l| ≥ 2^26, the subnormal rounding path, the inline
scale copies' h = 2^1023 branches off the axis, the coupling q form's overflow
triggers one at a time) and for every fix above. A "keep in step" note now sits on
`_bm_scale2` and names all eight inline copies. Two wrong test labels corrected (one
checked the +z call's error code for a −z point).

## [2.6.1] - 2026-09-23 — the Gaussian-beam module made fast, without moving a bit

The roadmap's 2.6.x row: recover what the 2.6.0 review's range-safety fixes cost.
Everything outside the LG amplitude is **bit-identical to 2.6.0** for every input —
checked by the optimizers and by an independent verifier on ≥200k fuzz cases per
public function plus exhaustive 24⁴ special-value grids (signed zeros, subnormals,
NaN/inf in every argument and struct field, refusals), **0 unexplained
differences**. The LG amplitude was rewritten and is faster AND more accurate.
Suite **7656 → 7863 assertions across 32 suites**, 0 failed; `cyrius audit` exits 0;
`#must_use` 461, 0 lost. Benchmarks 149 → 151.

### Performance — same-binary A/B, interleaved, with an A/A control pair
| Row | 2.6.0 | 2.6.1 |
|---|---|---|
| `beam/thin_lens` | 123 ns | 44 ns |
| mirror / interface / curved interface | 123 / 131 / 132 | 45 / 46 / 54 |
| `beam/propagate` | 149 | 90 |
| general `beam_abcd` (b·c ≠ 0) | 146 | 118 |
| `beam/coupling_efficiency` | 103 | 66 |
| `gaussian_curvature` / R | 50 / 50 | 40 / 41 |
| `beam_curvature` | 20 | 14 |
| `beam/gaussian_intensity` | 106 | 100 |
| `beam/hg_mode_field_3_2` | 296 | 261 |
| `beam/lg_mode_field_2_3` | 418 | 271 |
| LG amplitude LG₆₀,₆₀ / LG₂₀₀,₂₀₀ | 2598 / 8240 | 1119 / 3216 |

How: B = 0 elements (lenses, mirrors, interfaces) skip an `atan2` that provably
returns the zero it is added to; free space takes an exact shortcut; divisions by a
power-of-two scale became multiplies by its exact reciprocal (`_bm_inv2`, identical
bits in every case); validity tests became integer compares on the bit patterns;
the LG amplitude lost most of its `ln` calls (a ln k! table, C(p+|l|, p) as one
exact product, a double-double exponent). ⚠ **Two rows got slower, recorded:** the
LG far-tail shell r/w ∈ [26.5, ~27.5] at low orders, up to 1.8× (amplitudes below
1e-300 of peak, the cost of correctly rounded subnormals), and
`gaussian_beam_radius`'s far field, +4% (the cost of the overflow fix below).

### Fixed
- **LG amplitude at extreme beam radii** — at w near 2^-1022 or above 2^60, 2.6.0
  returned **13,447 false infinities and 3,880 false zeros** across an 800k-point
  sweep (its "no NaN/inf/false zero" claim had only been measured at w = 1). 2.6.1
  has none, and is at least as accurate per order everywhere: e.g. LG₀,₄₀₀₀ worst
  error 2.2e-13 → **2.4e-15** of peak, LG₆₀,₆₀ 1.1e-14 → **2.2e-15**. Orders with
  p + |l| > 2^52 are now refused (i64 sums could wrap into NaN as success).
- **`gaussian_beam_radius` returned +inf as success** once z/z_R overflowed, even
  where w = |z|·w0/z_R is representable (w0 = 1e-150, λ = 1e-10, z = 1e100: true w
  3.2e239), and `gaussian_intensity` turned that into NaN as success. It now
  computes that w, and refuses a w that is itself beyond the double range — in the
  far AND near field.
- `beam_abcd`'s doc said `PK_ERR_DIVISION_BY_ZERO` was unreachable; c·q + d can
  underflow to 0 (q = 2^100 + i·2^-1000 through f = 2^100). Doc corrected and pinned.

### Changed — documentation
- ⛔ **"Every `f64_*` op is a real call" was wrong**, in the roadmap and in
  `pbr_core.cyr`. Disassembly shows `f64_mul` compiles to `movq`/`mulsd`/`movq`
  inline (~2.1 ns; `f64_div` ~4.5 ns); a user-function call adds ~1-3 ns; `ln`
  ~43 ns and `atan2` ~53 ns are what cost. Recorded as a roadmap constraint, with the
  same-binary A/B method (rename one module copy, include both, A/A pair).
- roadmap: the 2.6.x row is done; a 2.6.2 row carries the verification's remaining
  low-severity findings.

### Review
Three optimizer groups, each re-verified by two independent agents; the LG rework
was rejected once (it overflowed at tiny w) and accepted in round 3; a final
36-agent pass (bit-identity, LG accuracy, 135+ mutants, same-binary perf, code
review) confirmed the claims above and raised 28 findings. The one that made a
claim false (the near-field overflow) is fixed here; the rest — mostly test pins
for mutants the suite does not kill, plus three pre-existing extreme-range
defects — are the roadmap's 2.6.2 row.

## [2.6.0] - 2026-09-22 — Gaussian beam optics, and the roadmap pinned to releases

The first release of the port-era capability work. Every open roadmap item is now
pinned to the minor that ships it (2.6.0 → 2.17.0), and this one closes two of them:
**Hermite-/Laguerre-Gaussian modes with M²**, and **orbital angular momentum**. It
also rebuilds what 1.2.0 removed with the bijli re-exports: from 1.2.0 until now
prakash had no Gaussian-beam support in any form. Suite **7201 → 7656
assertions across 32 suites**, 0 failed. Reference coverage **453/453**. `cyrius audit`
exits 0; fmt, lint, `doc --check`, vet, deny clean; `deps --verify` 112/112;
`#must_use` 430 → **461**, 0 lost. Benchmarks 139 → **149**.

### Added — `wave_beam` (new module, 39 public functions)
Not a port: the Rust crate never had it natively, so there is no fidelity
reference. Every formula is pinned against the literature or an independent
implementation, never against itself.
- **TEM00 closed forms** — `gaussian_rayleigh_range`, `gaussian_beam_radius`,
  `gaussian_curvature` (1/R, finite everywhere), `gaussian_radius_of_curvature`
  (+inf at the waist, as a value, not an error), `gaussian_gouy_phase`,
  `gaussian_divergence`, `gaussian_intensity`, `gaussian_power_fraction`, and
  `gaussian_beam_radius_m2` for real beams (ISO 11146).
- **`GaussianBeam` — the q parameter through ABCD optics.** `gaussian_beam_new`,
  `gaussian_beam_from_q`; elements `beam_propagate`, `beam_thin_lens`,
  `beam_mirror`, `beam_interface`, `beam_curved_interface`, `beam_abcd`, each
  updating the beam IN PLACE (the bump allocator never frees, so a per-element
  builder would leak); queries `beam_radius`, `beam_waist_radius`,
  `beam_waist_distance`, `beam_curvature`, `beam_rayleigh_range`, `beam_gouy_phase`.
  The local wavelength follows the medium through det(ABCD) = n_in/n_out, and the
  Gouy phase accumulates as −arg(A + B/q) per element, so mode superpositions stay
  correct through lenses, not only in free space.
- **`beam_resonator_mode`** — the self-consistent mode of a round-trip matrix
  (Kogelnik & Li 1966). ⚠ A symmetric confocal cavity is **refused**: its round
  trip is exactly −I, every q reproduces itself, and the textbook confocal spot is a
  g → 0 limit the matrix does not carry. The first test written for it assumed
  otherwise and was wrong; the function was right.
- **`beam_coupling_efficiency`** — TEM00 mode overlap with size and curvature
  mismatch. At two waists it IS `ray_fiber`'s `coupling_efficiency_gaussian`, and
  the suite pins the two to each other.
- **Modes** — `hermite_poly`, `laguerre_poly` (A&S 22.7 recurrences);
  `hg_mode_field` / `hg_mode_intensity`, `lg_mode_field` / `lg_mode_intensity`,
  normalised to unit power and evaluated on a `GaussianBeam`'s current plane
  (curvature phase and (N+1)·Gouy included); `lg_mode_peak_radius`. The fields go
  through rescaled normalised recurrences (Hermite functions; the difference form
  of the Laguerre functions), never forming H_n, L_p or a factorial: HG₇₆₀ and
  LG₃₈₀,₃ normalise to 1e-9 on a sampled grid, and HG to n = 2000 and LG to
  |l| = 4000 match mpmath to ≤ 2.2e-13 of peak, where H₄₀ alone is ~1e29.
- **Beam quality** — `hg_mode_m2`, `lg_mode_m2`, `beam_m2` (π W₀θ/λ),
  `beam_parameter_product`, and `beam_second_moment_radius` (ISO 11146 D4σ from a
  sampled profile, centroid removed in a second pass).
- **Orbital angular momentum** — LG fields carry e^{−ilφ}, which in this module's
  e^{+iωt} convention is **+lħ per photon**; `oam_flux` (lPλ₀/2πc, the torque on an
  absorber) and `spiral_phase_plate_step` (lλ/(n_rel − 1)).
- ⚠ **Conventions are stated in the module header because sources disagree on
  every one**: e^{+iωt} time dependence (Siegman; Saleh & Teich), q = z + i·z_R, w as
  the 1/e² intensity radius, `wavelength` as the in-medium wavelength, ABCD on
  (height, real slope).

### Tests — tests/wave_beam.tcyr, 455 assertions
- **Values** against mpmath at 50 digits on the same double inputs (the reference
  scripts share no code with the module), including Hermite/Laguerre and HG/LG
  fields evaluated with mpmath's own polynomials and explicit factorials.
- **Independent closed forms**: Self's lens formula (Appl. Opt. 22, 658) for the
  image waist; Kogelnik & Li and Siegman's symmetric-cavity forms for resonator
  modes; a thick lens built from two curved interfaces focusing at the back focal
  distance `lens_cardinal_points` computes by paraxial optics.
- **Integrals**: intensity → power, power fraction → that integral, unit power of
  HG/LG modes (HG₆₀ and LG₂₀,₁₅ at 1e-12; HG₇₆₀ and LG₃₈₀,₃ at 1e-9), orthogonality with curvature and Gouy phases
  present, and TEM00 coupling against a numerical overlap of the complex fields.
- **Bases pinned against each other**: LG₀,±₁ = (HG₁₀ ∓ iHG₀₁)/√2 and
  LG₁₀ = −(HG₂₀ + HG₀₂)/√2 at three points — the assertion that fixes the sign of l.
- **M² by measurement**: each mode's intensity is sampled at its waist and one
  Rayleigh range out, its D4σ radius measured by `beam_second_moment_radius`, and M²
  recovered from the pair: 2m+1 for HG_m0 (m = 0..3), 5 for LG₁,₂.
- A mechanical null-handle sweep (the 2.4.9 method) over all 39 public functions,
  handles zeroed and then counts at 4: 78 probes, 0 crashes — run on the draft and
  again on the final module.

### Review — 2 rounds, before release
**Round 1: 55 agents** — three literature audits (TEM00/M²; ABCD, Gouy, resonator,
coupling; HG/LG/OAM), a mutation tester, a robustness prober, and one skeptic per
finding. **Every formula, sign and convention was confirmed independently**:
the Gouy rule −arg(A + B/q) and its sign against FFT angular-spectrum propagation
through lenses, diverging lenses, virtual waists, A < 0 composites and curved
interfaces into glass (phase, amplitude and q to 1e-12); the fields against the
paraxial wave equation by finite differences (residual 1e-7 to 2.6e-6 with the
e^{−ikz} carrier, 2.0 with the opposite one); the OAM sign and the spiral-plate
direction by derivation; the coupling formula, the resonator formula and the
ISO 11146 definitions against their sources. 50 findings, **46 confirmed, 4
refuted** as equivalent mutants — all numerical edge cases or assertions that could
not fail. Fixed:
- **`gaussian_power_fraction` returned fractions above 1** (1.00073 at a = 19.3w).
  The expm1 helper claimed to be "the same construction as spectral_core's
  `_expm1`" and had dropped its saturation guard; for 2a²/w² in 708-745, e^{−x} is
  subnormal and the Kahan ratio wandered either side of 1. Guard restored; exactly
  1 there now, and a sweep pins ≤ 1 and monotone.
- **HG_m silently lost its outer lobes for m ≳ 745**, and **LG_pl returned NaN
  inside the mode for p ≳ 355** (inf for |l| ≳ 3850) — the seed e^{−t²/2} underflowed
  past |t| ≈ 37.6, and the raw L_p^|l| overflowed on the outer rings. Both recurrences
  are now rescaled (2^±512) with the Gaussian applied in log form; the old HG path is
  kept where it cannot underflow (|t| < 36), so in-range values do not move. The
  docstrings that claimed "high orders neither overflow nor underflow" were false and
  are rewritten. HG₈₀₀, HG₇₆₀, LG₄₀₀,₀, LG₃₈₀,₃ and LG₀,₄₀₀₀ are pinned to mpmath.
- **`beam_resonator_mode` returned a mode made of rounding error for a confocal
  cavity** built in floating point (−I plus 1e-16 of noise passed `s > 0`), and let a
  NaN determinant through. Stability edges are refused with a 1e-12·(|a|+|d|)
  margin, NaN fails the det test, and q is built directly rather than as 1/(1/q).
- **`beam_abcd`** stored a wavelength that had over/underflowed, and an a = 0 element
  on |q| ≳ 1e154 put NaN into the Gouy phase through 0·inf. It now validates the new
  wavelength and forms every square on power-of-two-scaled values — the same bits
  wherever the old form was representable, finite answers where it was not. The same
  scaling went into `gaussian_curvature`, `gaussian_radius_of_curvature`,
  `beam_radius`, `beam_curvature`; `gaussian_rayleigh_range` now refuses a z_R that
  is not representable (every closed form and `gaussian_beam_new` inherit it).
- `hermite_poly(odd n ≥ 271, 0)` returned NaN for an exact 0 (closed form at x = 0
  now); a zero-amplitude field far off axis came back as 0·NaN; `hg_mode_m2` /
  `lg_mode_m2` wrapped negative for orders near 2^62 (now f64), and l = INT64_MIN is
  refused; `gaussian_intensity` and `oam_flux` refuse a negative or non-finite power
  (oam_flux(l, −P) was indistinguishable from oam_flux(−l, P)).
- **Docs**: the Gouy phase of a B = 0 element is π, not 0, when A < 0 (an inverting
  relay); `beam_gouy_phase` starts at atan(Re q/Im q) for `from_q` and resonator beams.
- **Tests**: 95 assertions added in round 1. **38 of them fail against the pre-review module**
  (run as a copy), which is what makes them regression pins rather than coverage.
  Three existing assertions were VACUOUS — each input was also refused by an earlier
  check, so deleting the guard it was named for left the suite green (the resonator
  det test, and two second-moment refusals); each now has an input only its own guard
  can refuse. One pin sat at a radius where the old code still worked and was moved
  past the failure it claimed to cover.

**Round 2: 24 agents** re-verified the fixes — an accuracy sweep against mpmath
(HG to n = 2000, LG to p = 400 and |l| = 4000, every path switch and rescale point),
a bit-identity comparison with the pre-review code (**0 differences in ~50,000
chained normal-range cases**, so "same bits in range" holds), and 135 mutants of the
changed lines. It confirmed six code defects in the round-1 fixes themselves:
- **LG accuracy regressed at large |l|** — the new exponent summed ln a! term by term
  and subtracted it from a·ln s and s, each ~1e4: 2.5e-12 at |l| = 1500, 18× the
  pre-review code. E now uses Stirling's ratio for |l| ≥ 10, and the recurrence is the
  DIFFERENCE form scipy's `eval_genlaguerre` uses (the three-term form cancels near
  the axis: 3e-12 of peak for LG₄₀₀,₀). Measured, error as a fraction of peak:
  LG₁₀₀,₀ 2.7e-13 → **4.8e-15**, LG₄₀₀,₀ 3.1e-12 → **1.9e-14**, LG₀,₁₅₀₀ 3.2e-12 →
  **8.2e-14**, LG₀,₄₀₀₀ 2.0e-11 → **2.2e-13**; no NaN, inf or false zero at any of
  ~24,000 radii across 13 modes.
- **LG returned NaN/inf as success past s = 2^512** — s is now capped at 2^200, where
  e^{−s/2} is below every double for any order.
- **The resonator judged stability with det = 1 assumed** while the det check admits
  1e-9 of slack, 500× the stability margin, so a slightly-unstable matrix got a mode.
  It now uses the matrix's own determinant.
- **Subnormal z_R and Im q were accepted** and spoiled what was built on them (1e-4
  errors, a Gouy step of exactly 0); results must now be normal doubles.
- `gaussian_intensity` still squared w (a spurious 0 for w ≈ 1e155); `beam_waist_radius`
  was unscaled; LG_0,1 dropped to 0 for r/w < 1.6e-162 where s = 2(r/w)² underflows.
- The Hermite |t| < 36 path was described as "unchanged" while it multiplied by the
  reciprocal of π^{1/4} instead of dividing (1-ulp moves) — it divides again, and is
  now unchanged bit for bit.
Round 2 added 62 assertions; **16 fail against the round-1 code**. Two of this
release's own test pins were vacuous and are corrected: an intensity compared as
0 == 0 where |u|² legitimately underflows (now a field comparison), and a
NaN-determinant input that the margin refuses before the guard it was named for.

⚠ **A doc comment was displaced by an insertion, exactly as CLAUDE.md warns for
`#must_use`.** Inserting the `beam/*` benches directly above `fn main` in
tests/prakash.bcyr left main's doc line on the new block; `cyrius audit` caught it
(1 undocumented function), `check-must-use.sh` could not.

### Changed
- **roadmap** — rewritten as a release plan: every open item is pinned to a minor
  (2.6.0 Gaussian beams through 2.17.0 CIE 2006), with the three dependency edges
  that constrain the order. The "demand-gated, do not start" framing and the
  consumer-survey section are removed; the research audit's three still-open gaps
  (Gaussian beams, absorbing thin films, fiber dispersion) and the 3×3 polarization
  ray tracing it marked implemented but never built are now pinned items (2.6.0,
  2.10.0, 2.11.0).
- **scripts/check-must-use.sh** — the current side now includes untracked files.
  With `git ls-files` alone a new module was invisible until staged: the gate said
  430 while CLAUDE.md's grep reconciliation said 461, and a function moved into a new
  unstaged file would have been reported lost.
- `wave_beam` joins `[lib]` and `[lib.ai]` after `wave_pattern`; it needs no stdlib
  fold beyond the existing sidecar (ganita for atan2) and no hisab.

### Performance
- New rows only (`beam/*`): `gaussian_beam_radius` 43 ns, `gaussian_intensity` 108 ns,
  `thin_lens` 121 ns, `propagate` 147 ns, `coupling_efficiency` 106 ns,
  `hermite_poly_20` 93 ns, `laguerre_poly_10` 93 ns, `hg_mode_field_3_2` 305 ns,
  `lg_mode_field_2_3` 449 ns, `second_moment_256` 2.67 µs. No existing row is claimed
  to move.
- ⚠ **The review's range-safety cost time, and it is recorded rather than hidden.**
  Against the pre-review draft of this module, in the same harness: `lg_mode_field`
  240 → 449 ns (the normalised recurrence and its ln/exp exponent), `thin_lens`
  87 → 121 and `propagate` 115 → 147 ns (scaled squaring: four divisions and two
  normality checks). No release shipped the faster forms, so nothing regressed; the
  recovery candidates are a 2.6.x patch row in the roadmap, to be proven same-binary.

## [2.5.1] - 2026-09-22 — the roadmap's remaining work was consumer work: a fabricated registration, a reset that missed six pointers, and ranga's upgrade path proven

"Continue the roadmap" started with a measurement, not a build: every open item
(1–11) is demand-gated, so a survey of every local repo (plus kiran on GitHub)
checked who actually consumes prakash and what they ask for. **Nobody asks for any of
items 1–11**, and item 12 was wrong — it listed ranga as blocked on moving to Cyrius,
when ranga already vendors `dist/prakash.cyr` (at 2.2.8), and it omitted tanmatra.
The survey also turned up two live defects. Suite **7171 → 7201 assertions across 31
suites**, 0 failed. Reference coverage **414/414**. `cyrius audit` exits 0; fmt, lint,
`doc --check` (63 files), vet, deny clean; `deps --verify` 112/112; `#must_use`
429 → **430**, 0 lost. Benchmarks 139.

### Fixed
- ⛔ **ai — `ai_register_agent` reported success when daimon refused it.** It posted to
  `/v1/agents/register`, a path daimon does not have: the request falls into its
  GET-only `/v1/agents/{id}` branch and gets **405 `{"error":"method not allowed"}`**.
  The function never read the HTTP status, parsed that error body, found no
  `"agent_id"` (a field daimon has never sent), and returned `"unknown"` with
  **`PK_ERR_NONE`**. Reproduced against a live daimon 2.2.3: 405 and 404 both came back
  as success; only an unreachable port reported an error. It now posts to
  `POST /v1/agents` and returns daimon's integer `"id"` as a decimal cstring
  (`"1"`, `"2"` against the live server, through the regenerated
  `dist/prakash-ai.cyr`). Non-2xx is `PK_ERR_INVALID_PARAMETER`, a 2xx body that is
  not a JSON object `PK_ERR_PARSE`, a missing or non-integer id
  `PK_ERR_INVALID_PARAMETER`, per `src/error.cyr`'s bad-bytes / wrong-schema split.
  ⚠ **The success value changes shape**: an id string such as `"7"` where the old
  code could only ever return `"unknown"`. No repo consumes the ai bundle. The
  response interpretation moved into `_ai_register_response` so every branch is
  tested offline: tests/ai.tcyr **39 → 62**. Four mutants (status ceiling, status
  floor, the Rust-era `"agent_id"` field, a non-object body) and the two the review
  found (a status branch that falls through, a float id — bayan truncates 7.9 to 7)
  each fail it.
- ⛔ **spectral_photometry / wave_pattern — `prakash_reset_caches()` missed the
  2D-diffraction scratch, so the documented `alloc_reset()` recipe corrupted memory.**
  2.3.7 made it the required partner of `alloc_reset()`; 2.3.8 then gave
  `wave_pattern` six grow-only scratch pointers that it never cleared. With the recipe
  followed exactly, the next `diffraction_pattern_circular(64, 10)` wrote into a block
  the allocator had already handed back: **12,416 of a fresh 16,384-word consumer
  buffer overwritten**, and the returned pattern wrong, with no error. The reset
  cannot call forward into `wave_pattern` (a spectral-only build would not link), so
  it now bumps `_prk_cache_epoch` (in `error.cyr`, which every module and suite
  includes) and `_pat_scratch` drops all six blocks when the epoch moves.
  tests/hardening.tcyr runs the recipe and pins both halves — no post-reset word is
  written (5,671 were, with either half of the fix removed) and the pattern stays
  bit-identical. Found by this release's review, not by the survey; the reset's own
  comment had said to "call it from here" if a third module ever cached, which a
  later module cannot be.
  **Swept as a class**: every module-level variable in `src/` that is assigned at run
  time or has its address taken — 27 — is now covered: 21 tables cleared directly, 6
  scratch pointers through the epoch.
- **Stale comments that documented a defect or a false premise:**
  `src/pbr_advanced.cyr` still said the split sum "needs k = alpha^2/2" and that A + B
  = 1 at roughness 0 "settles it" — the 2.2.7 error 2.2.8 fixed, beside the correct
  code. `src/pbr_core.cyr` said soorat evaluates `pbr_fresnel_schlick` per pixel
  (soorat runs its own WGSL copy). `spd_from_function` advised sampling finely to
  keep narrow lines, which cannot help colour (below). `src/wave_pattern.cyr` named
  soorat, kiran and ranga as `pattern2d_new` users; none calls it.

### Added
- **`scripts/check-consumer-link.sh`** + a CI step — proves `dist/prakash.cyr` links as
  a consumer links it: straight through `cycc` (no dependency resolution against this
  manifest), only the 19 leaves in `dist/prakash.deps`, **no hisab**, over the surface
  ranga calls and re-exports, with ranga's own pinned values (D65 6503.46 K, D50
  5002.12 K). It requires `num_fft` to be the ONLY undefined function (proof hisab was
  absent) and requires an FFT entry point called without hisab to be refused *for
  num_fft*. Mutation-checked: hisab linked, a leaf missing from the sidecar, and a
  renamed FFT function each fail it. `--root DIR` compiles against another project's
  `lib/`: **ranga's own configuration — cyrius 6.6.2 and its vendored stdlib — passes**
  (`--root ~/Repos/ranga ~/.cyrius/versions/6.6.2/bin/cycc`). CI runs it bare.
- **`docs/guides/upgrading.md`** — what a consumer of the bundle sees from 2.2.8 to now.
  Everything ranga calls is bit-identical apart from allocation guards; 24 global
  names were added and none removed, with no collision against ranga's 784 names or
  its `lib/`; `color_rendering_index` (re-exported by ranga) moved at 2.4.8; and the
  reset hazard above, which 2.2.8 had in its worst form.
- **A Consumers section in `docs/architecture/overview.md`**, which CLAUDE.md requires
  and which did not exist: ranga (Cyrius, spectral), tanmatra, soorat and kiran (Rust
  1.x; only tanmatra plans to move). Crate pins read from their `Cargo.lock`s, kiran's
  from GitHub.
- **A line-spectrum caveat on `spd_to_xyz`**, measured: an SPD off the 380 + 5k nm grid
  is read only at those points, so a 1 nm-FWHM line reads **4.70×** on a sample (590.0
  nm), 1.19× at 589.3 nm and **0** between samples (592.5 nm); a 0.1 nm line reads 0.
  10 nm is right to 0.04%. tanmatra's planned M6 grid uses 0.1 and 1 nm lines.

### Changed — documentation
- **Every consumer statement was wrong in at least one way.** roadmap, README and
  CLAUDE.md said ranga used lens effects (it uses spectral/colour only), soorat
  prakash's Cook-Torrance (it hand-copies it into WGSL), kiran its lighting math (it
  re-exports modules and calls none), and omitted tanmatra. Corrected from the repos
  themselves. The roadmap also credited hisab with prakash's complex arithmetic;
  `num_fft` is the only hisab function prakash calls (checked against every call).
- **roadmap** — item 12 is "Consumers — their move", per consumer; the bucket table
  gains a Consumers row; the survey is recorded (no ask for items 1–11; item 8's
  joshua exists on GitHub and reaches prakash 1.x only through kiran). CLAUDE.md's
  version line said 2.4.x.
- `docs/guides/allocation.md` states the pre-2.5.1 reset gap.

### Review
An adversarial review of this diff (four lenses, one skeptic per finding) returned
31 findings: **22 confirmed, 9 refuted**. Beyond the reset defect above it caught the
upgrade guide claiming CI checked ranga's 6.6.2 setup (it checked neither the
toolchain nor ranga's stdlib — now `--root`, and the wording says what CI holds), a
missing 2.4.6 LSA row in the guide's value table, the gate's check 3 accepting a
refusal for the wrong function, the gate going through dependency resolution, and
"ranga reads Xyz with raw load64" (its source uses the accessors; its tests pin the
layout). Two of this release's own rows were wrong before the review and were fixed
by checking: 2.4.9 #16 was a leak, not a value change, and `coating_reflectance` is
in `wave_diffraction`.

### Performance
- None claimed. The epoch check is one compare per scratch request:
  `wave/diffraction_pattern_2d_8x8` 13,666 → 13,822 ns (+1.1%) and
  `lens/seidel_coefficients` 56 → 58 ns, both inside this host's noise.

## [2.5.0] - 2026-09-22 — lens and OPD magnitudes: the 2.4.8 critic's five, confirmed against the tracer and fixed

The five findings the 2.4.8 audit's completeness critic reported, which 2.4.8's
release notes did not surface and 2.4.9 filed unverified as roadmap item 1. **Each was
reproduced against this library's own ray tracer before a line of source changed**,
and all five were real at exactly the magnitudes reported. Suite **7121 → 7171
assertions across 31 suites**, 0 failed. Reference coverage **414/414**. `cyrius audit`
exits 0; fmt, lint, `doc --check` (63 files), vet, deny clean; `deps --verify` 112/112;
`#must_use` 429, 0 lost. Benchmarks 138 → 139.

### Breaking — published values move
No signature, struct layout or error code changes. The break is in the numbers, which
were wrong.

| API | Change | Factor at n = 1.5 | Migration for stored values |
|---|---|---|---|
| `SeidelCoefficients_spherical` | multiplier φ³·n/(4(n−1)²) → **φ³/4** | ÷ 6 | × (n−1)²/n |
| `SeidelCoefficients_coma` | multiplier φ²/(2(n−1)) → **φ²/2** | ÷ 2 | × (n−1); sign convention unchanged |
| `lens_longitudinal_spherical_aberration` | → **h²𝔅/(8f)**, a length (was ∝ 1/f²) | × 16.7 at f = 100 | × f(n−1)²/n |
| `optical_path_difference`, `opd_fan` | every ray now ends at the chief ray's image-plane intercept | pure spherical: old = **−3W** | none for a mixed wavefront — recompute |

The old OPD was W − h·dW/dh, derived and measured for spherical (−3.001 to −3.016×).
That makes it −W for pure defocus and 0 for tilt, so no single factor converts it.
An image plane in front of the last surface (a virtual image) is also handled now.
Its final leg counts negative, where 2.4.9 dropped that leg entirely.
Unchanged: `astigmatism`, `field_curvature`, `distortion`, every best-form argmin and
the aplanatic zero, `optical_path_length`, the `OpdPoint` layout.

### Fixed
- **lens — `lens_seidel_coefficients` prefactors.** The bracket was already Welford's;
  the multipliers were not. `spherical` came out n/(n−1)² too large and `coma`
  1/(n−1) too large. Four audits of this bracket (2.2.6, 2.2.8, 2.4.6, 2.4.9) checked
  its best-form argmin and aplanatic zero. Both are invariant under any positive
  factor, so all four passed over it. Code/traced, equiconvex singlet, t = 1, n = 1.5:

  | | R = 100 | R = 200 | R = 400 | 2.4.9, R = 400 |
  |---|---|---|---|---|
  | S₁/h⁴ | 1.0047 | 1.0024 | 1.0012 | 6.007 |
  | tangential coma | 1.0159 | 1.0082 | 1.0041 | 2.008 |
  | LSA | 1.0047 | 1.0024 | 1.0012 | 0.015 |

  The residual is lens thickness, and it halves each time R doubles. At n = 1.8,
  R = 400 it is 1.0015 / 1.0015 / 1.0039. The 2.2.8 comment calling cterm2 = 1/(2(n−1))
  "a consistent normalisation" is corrected in place. The header now states the
  normalisation to Welford's sums (`spherical` = S₁/h⁴, `coma` = −S₂/(h²H), …).
  It also states the measured meaning of the coma sign: tangential coma =
  −(3/2)·`coma`·h²θf, so `coma` < 0 is a flare pointing away from the axis.
- **lens — `lens_longitudinal_spherical_aberration` divided by 2φ where LSA = S₁/(2u′²),
  u′ = hφ, needs 2φ².** On top of the prefactor, that made it f(n−1)²/n too small —
  16.7× at f = 100, 33× at 200, 67× at 400. 2.4.6 computed the 16.7× gap against the
  textbook h²𝔅/(8f) and set it aside as a normalisation convention. The trace says
  otherwise: z_paraxial − z_marginal = 0.016562 at R = 100, h = 1, against 0.016639
  now. Before, it was 0.000997.
- **ray_simulate — `optical_path_difference` and `opd_fan` measured −3× the wavefront
  aberration, sign flipped.** Each subtracted two `optical_path_length`s ending where
  each ray met the image plane, which is a different point per ray. A wavefront
  aberration is only defined against a common point. Both now end every ray at P, the
  chief ray's intercept: W = [OPL to the last surface + n′·|Q − P|] − [chief OPL to P].
  New internal helpers `_sim_opl_to_last`, `_sim_leg_to_point`, `_sim_chief_ref`.
  Against Welford's −h⁴𝔅/(32f³): 0.9953 / 0.9955 / 0.9958 / 0.9962 at h = 1..4 (2.4.9:
  −2.987 … −3.004).
- **examples/camera_lens — the OPD fan printed the normalised pupil coordinate with an
  "mm" label**, so every height was 5× too small (−1.00 … 1.00 "mm" across a 5 mm fan).
  `OpdPoint`'s comment now says the field is normalised.
- **docs/architecture/math.md published the wrong multipliers from 2.4.7 to 2.4.9**, and
  called the two shape checks "the reason to trust these rather than the algebra".
  Rewritten: Welford's sums with h and H, the normalisation, a table of what each
  predicts (LSA, W₀₄₀, tangential coma), the traced table above, a statement of what
  each kind of check can and cannot see, and a new *Wavefront Aberration (OPD)* section.
- **docs/development/roadmap.md** — item 1 removed (12 items, no known defect open). One
  sentence still said the decoder families "have not been checked"; 2.4.9's mechanical
  null sweep covered them. Release buckets rolled forward to 2.5.x patch / 2.6.x minor.

### Tests — every new pin mutation-checked, one literal at a time
tests/lens.tcyr traces the singlet with `ray_trace`, which shares no code with
lens.cyr. It pins LSA, S₁ and tangential coma to it at n = 1.5 and 1.8 (0.5% / 0.5% /
1% at R = 400), and pins the residual shrinking monotonically as R = 100 → 200 → 400.
tests/ray_simulate.tcyr pins OPD to Welford's W₀₄₀ at h = 1..4 (1%), its sign, the
h⁴ law, and the **Hamilton relation**: the tracer's transverse ray error equals
f·dW/dh, measured 1.0001–1.0032. It also pins a virtual-image OPD for the diverging
singlet (1.0049–1.0058), and checks `opd_fan` against `optical_path_difference` bit
for bit.

| Mutant | Fails |
|---|---|
| M1 `spherical` multiplier back to φ³·n/(4(n−1)²) | 7 (S₁ trace ×2, LSA↔S₁ ×4, R = 100 residual) |
| M2 `coma` multiplier back to φ²/(2(n−1)) | 3 (coma trace ×2, residual) |
| M3 LSA divisor back to 2φ | 10 |
| M4 the whole 2.4.9 `ray_simulate.cyr` | 9 (W₀₄₀ ×4, sign, Hamilton ×4 — it measured −0.3332) |
| M5 virtual-image leg unsigned | 4 (it measured W(1) = +0.0201, 48,000×) |

⚠ **Recorded because they do NOT fire.** The h⁴ law passes M4 (16.019): subtracting
h·dW/dh preserves the power law. The convergence ordering passes M1 by itself, since
a constant factor leaves the ordering intact; the absolute bands catch it. And
2.4.6's LSA↔S₁ relation pin, rewritten here for 2φ², held **both** functions at the
same wrong divisor for three releases. A relation pin catches drift between two
functions, never both being wrong. The self-derived value pin `LSA(10, 100, 1.5) = 0.1`
is replaced by Welford's 1.66667, labelled as a value lock whose physics check is
the traced group.

### Added
- **bench `ray/optical_path_difference`** — 1.116 µs, two traces (`optical_path_length`
  is 581 ns).

### Performance
- None claimed. `lens/seidel_coefficients` read 58 and 56 ns in this release's two runs,
  against 58 / 59 / 60 across 2.4.6–2.4.9. That is inside this host's noise.

### Upstream
- **bayan: the decoder defect 2.4.9 pinned is filed** at `docs/development/issues/
  2026-09-22-prakash-f64-parse-double-rounding-at-midpoint.md` in the bayan repo, with a
  self-proving repro (exit 4 today, 0 when fixed) and 27 vectors. Root cause, measured
  by replaying `_d_decimal_to_f64`'s slow path with bayan's own helpers: **double
  rounding**. W·10^E is rounded to 64 bits, which lands values within 0.33–2.04 LSB of
  the midpoint EXACTLY on it (27/27 at `low == 0x400`), and that false tie then rounds
  to even. So the error goes both ways (13 up, 14 down), and only odd doubles fail
  (27/27). Rate at bayan 1.5.6: 22 per 10⁶ across all doubles. bayan's own oracle
  fixture is 328 lines, which gives about a 0.7% chance of containing one. prakash's
  hardening pin stays until the fix lands.

### Process — owned
2.4.6 computed the 16.7× LSA gap and called it a convention, and wrote a value pin
derived from the code. 2.4.7 published the wrong multipliers in math.md and presented
shape checks as sufficient. 2.4.8 had all five findings in its audit output and did
not surface them. The roadmap now records the constraint that would have caught
them: *when a formula has an independent implementation in this library, pin
against it*.

## [2.4.9] - 2026-09-22 — the 2.4.8 audit's twenty lower-severity findings, each reproduced before it was repaired

The twenty findings 2.4.8 filed unverified. **Every one was reproduced by hand first**,
and that mattered: three of the finders' proposed fixes were wrong or incomplete, and
two of the repairs uncovered defects no finder had reported. Suite **6796 → 7121
assertions across 31 suites**, 0 failed. Reference coverage **414/414**. `cyrius audit`
exits 0; fmt, lint, `doc --check`, vet, deny clean; untracked deferrals 0;
`deps --verify` 112/112; `#must_use` 429, 0 lost.

⚠ **Where the finders were wrong, measured rather than argued:**
- **#10** proposed qualifying the JSON float claim as "bit-exact within |x| ~ 1e±30".
  Measured: bayan's decoder mis-rounds **2 in 200,000 random doubles inside prakash's own
  1e-16…1e16 band** (e.g. `1.621274542797433e-9`). There is no safe band — only a rate.
- **#20** counted 13 `_pbr_eps15()` call sites. It is **12** — this release removed one.
- **#19** said the anisotropic GGX disagreed with the isotropic one. After repairing the
  anisotropic form, the disagreement persisted in the OTHER direction: the **isotropic**
  GGX was the inexact one (below).

### Fixed — the null-handle class, swept mechanically (findings #1, #2, #3)

- ⛔ **68 public functions exited 139 on a null argument.** Findings #1–#3 named about
  twenty, across the Rgb/Xyz, Medium, Polarization, Stokes, Sellmeier, Zernike and
  ai.cyr families. Three previous releases had guarded this class by inspection (2.2.7
  encoders, 2.2.8 Spd, 2.4.8 Prescription) and each concluded it was done, so 2.4.9
  **measured it instead**: every public function in the library — 413 — was called in
  its own process with its handles, arrays and counts zeroed, then again with counts = 4
  so loop bodies were reached. **55 + 13 = 68 died with SIGSEGV**, spanning dispersion
  (`sellmeier_n_at`, `cauchy_n_at`, `abbe_number`, `prism_dispersion`, …), complex
  Fresnel, `ray_reflect_*`/`ray_refract_3d`/`ray_snell_3d`, the tracers
  (`trace_sequential`, `trace_recursive`, `spot_diagram`, `opd_fan`, …), paraxial,
  birefringence, Stokes, Zernike, colour conversion, both RGB PBR helpers, the nine JSON
  decoders fed a null buffer, and four lens functions taking an array and a count.
  Guarded at the lowest shared point where one exists — `_ser_obj` covers six decoders
  at once. **All 413 now survive both passes.** Sentinels follow the existing
  convention: 0 / 0.0, or `PK_ERR_INVALID_PARAMETER` / `PK_ERR_PARSE` through `err_out`.
  A null array with a count of 0 keeps its existing empty-input answer.
  ⚠ Several of these returned a **plausible value** rather than crashing once a lower
  function was guarded — `zernike_wf_strehl_ratio(0)` would have reported a perfect
  1.0, `biref_to_mueller(0)` a valid retarder matrix — so they are guarded directly
  rather than relying on their callees.

### Fixed — physics

- ⛔ **The isotropic GGX NDF was 19% low at its own alpha floor** — *not reported by the
  audit; found because #19's agreement test could not pass without it.* The 2.2.6 floor
  puts α² at 1e-16, and `ndh²(α² − 1) + 1` cannot hold that: `1e-16 − 1` rounds to
  `−(1 − 2⁻⁵³)`, so the sum is 1.11e-16 and D read **2.58e15 against the exact
  1/(πα²) = 3.18e15**. Rewritten as `ndh²·α² + (1 − ndh²)` — the same polynomial,
  exact at the floor. ⚠ **The first stable form cost 18%**: `(1−ndh)(1+ndh)` adds a
  multiply and an add, each a real call. Same binary, 4 interleaved pairs × 2e6:
  original 16–17 ns, that form **19–20 ns**, the shipped form **16 ns**.
- ⛔ **The anisotropic GGX kept the epsilon 2.2.6 removed from the isotropic one (#19).**
  With αx = αy and a consistent half-vector the two must agree exactly; aniso/iso read
  0.294661 at roughness 1e-4 and **0.000100 at 1e-5, n·h = 0.999**. Given the isotropic
  form's repair — the α floor, no epsilon — they now agree to 1e-9 from roughness 1 down
  to 1e-6. The 2.2.6 repair had never crossed the module boundary.

### Fixed — contracts

- **Four functions returned a null handle alongside `PK_ERR_NONE` on allocation failure
  (#15)** — `wavelength_to_rgb`, `medium_custom`, `ray_refract_3d`, and `ray_snell_3d`,
  which the finder did not name and a sweep of the class found. They now report
  `PK_ERR_ALLOCATION`. ⚠ **Not directly tested**: the suite has no way to make the bump
  allocator fail. Repaired by inspection, as the audit found it.
- **`prescription_to_json` refuses a NaN field instead of laundering it (#17).** A NaN
  radius encoded as `null` and decoded as +∞ — a legitimate flat surface — with
  `PK_ERR_NONE`. A genuine +∞ radius still round-trips.
- **`spd_to_json` refuses an empty Spd (#18)**, which its own decoder rejects.
- **`_cri_context` built the D-series reference and then discarded it (#16)** for every
  source below 5000 K — a 680-byte leak per CRI call on a bump allocator.

### Fixed — documentation, each number re-measured

- **#7 — the negative-zero test tested positive zero, and its comment had the behaviour
  backwards.** It stored `f64_neg(f64_from(0))`, which is +0.0 on cyrius (a quirk this
  repo already documents elsewhere), then concluded bayan drops zero's sign. A real
  `0x8000000000000000` round-trips bit-exactly as `"-0.0"`.
- **#10 — "floats survive a to_json/from_json cycle BIT-EXACTLY" is false**, in four
  places. The encoder is right; bayan's decoder mis-rounds ~1 in 10⁵ doubles by 1 ULP.
  The known-failing value is pinned at its defective result, so the caveat retires
  itself when bayan is fixed. Upstream's to fix — lib/ is not edited here.
- **#12 — `src/error.cyr`'s math-shim tables described cyrius 6.5.33.** On 6.6.6 /
  ganita 1.2.6 all five `f64_exp`/`pow` rows agree with Rust unshimmed, and only
  `pow(2, 0.5)` still diverges. The text ships in both bundles and told consumers
  integer powers were 1 ULP under when they are exact.
- **#11 — the split-sum accuracy table was measured against the superseded 2.2.7 LUT**:
  scale max error 0.5547 → **0.1803**, bias max 0.0861 → **0.1357** (understated 1.6x),
  and the worst scale point is at normal incidence, not grazing.
- **#13 — `docs/guides/allocation.md`**: `medium_to_json` 136 → **152** (grows with the
  name); `spd_to_json` 2,576 → **1,464–5,632** at 81 samples (grows with each value's
  decimal length). Every other row re-measured and reproduced exactly.
- **#8** the band-similarity table (F2 98.289 → **97.196**, F11 92.001 → **93.688**);
  **#9** the CCT paragraph, which described a superseded ±8% search and had become
  detached from its function when 2.4.8 inserted `_cri_golden`; **#14** a transposed
  digit (1.0162 → **1.0216**; the same slip in the released 2.2.8 entry is left as
  written); **#20** two call-site counts (seven → **ten**, eight → **twelve**).

### Fixed — two false claims of my own

- **`docs/architecture/math.md` (added 2.4.7) said the best-form and aplanatic checks are
  "the reason to trust" the Seidel formulas.** They check the bracket's ratios and are
  blind to any prefactor. Corrected, pointing at roadmap item 1.
- **The `tests/lens.tcyr` LSA value pin (added 2.4.6) is self-derived** — its expected
  0.1 is computed from the expression it tests. Labelled as the regression lock it is.

### Added — pins that would have caught the rest

- **V(λ) (#4)**: all 81 photopic entries asserted **bit-equal to CIE 1931 ȳ** (same
  function, two tables); `luminous_flux == 683·Y` bit-exact; monotonicity both flanks.
  The audit's corruption (V(475 nm) → 0.734) used to pass everything; it now fails 3.
- **Planck (#5)**: c1 and c2 against the exact 2019 SI values; B(λ, T) at three points to
  1e-9; the T⁵ scaling identity; and Wien's constant tied to c2 (`b = c2/4.965114…`)
  plus a numeric argmax scan. Dropping c1's factor of 2 — the 2.2.6 defect shape — used
  to pass everything; it now fails 4.
- **CCT (#6)**: the refinement itself must recover a blackbody's temperature to 0.1 K
  across 1000–25000 K (measured worst 0.077 K). Reverting 2.4.8's repair fails it at 15 of
  25 temperatures — both ends of the domain, where the Ra loop sees only the cold end.
- **GGX**: aniso ≡ iso from roughness 1 to 1e-6 at three n·h; the isotropic value at the
  floor against 1/(πα²). Each repair's mutant fails 6 and 9 assertions.
- **The 68 null guards**, generated from the same specification as the guards so the
  two lists cannot drift; removing one kills the suite binary.
- Also: the Karis fit's error as enforced bounds, band-similarity F2/F11, the best-form
  argmin at n = 1.6–1.8, raw-builtin tripwires behind the math shims, the -0.0 round
  trip on both sides, and the NaN / empty-Spd refusals.

### Not fixed — filed for a decision

- ⛔ **Five physics reports from 2.4.8's completeness critic were never surfaced in the
  2.4.8 release notes.** Measured against `ray_trace`, they report the Seidel S₁ and S₂
  prefactors ~6x and ~2x too large at n = 1.5, `lens_longitudinal_spherical_aberration`
  scaling as 1/f² where a length must scale as 1/f (it is the 16.7x gap 2.4.6 computed
  and set aside as a convention), and `optical_path_difference` returning −3x the
  wavefront aberration. **Not verified here and not in this release's scope**; fixing
  them moves published values, so it is a breaking change. Filed as roadmap item 1.

### Performance

**No change is claimed**, and the two places a regression was possible were measured
same-binary rather than read off the suite. Null guards: `cauchy_n_at` guarded vs
unguarded, 4 interleaved pairs × 3e6 — **7 ns and 7 ns** in every pair. The GGX rewrite:
16 ns vs the original's 16–17 ns (above). Across 138 rows: median **+0.00%**, mean
−0.23%; every guarded hot path is flat (`pbr/distribution_ggx` 17 → 16 ns,
`ray/sellmeier_n_at`, `spectral/rgb_luminance`, `wave/polarization_intensity`,
`pbr/cook_torrance` all +0.0%). `wave/bessel_j1` moved +14% and was not touched.

## [2.4.8] - 2026-09-22 — a multi-agent audit of the whole project: two wrong formulas, a SIGSEGV on a documented failure path, and two public functions that contradicted each other

The spectral and serialize constants were the brief; a 23-agent adversarial sweep over the
whole project was run alongside it, and what it found was not in spectral or serialize.
**Six repairs**, every one of them invisible to a green 31-suite run. Suite **6757 → 6796
assertions across 31 suites**, 0 failed. Reference coverage **414/414**. `cyrius audit`
exits 0; fmt, lint, `doc --check`, vet, deny clean; `deps --verify` 112/112; `#must_use`
**429** (the new `_cri_golden`), 0 lost.

⚠ **Method, since it is the reason these were found at all.** Six finders swept distinct
lenses — spectral physics, CIE module logic, serialize, duplicated formulas, memory safety,
and claims-vs-reality — and every candidate was put to two adversarial verifiers instructed
to REFUTE it, one reproducing the measurement independently and one attacking the reference
value. 28 candidates, 8 verified, 7 survived, 1 refuted. Every number below was
re-measured by hand before the repair was written.

### Breaking

- ⛔ **`polarization_circular_right` and `polarization_circular_left` swap sign.** prakash
  exported **two public "right-circular" constructors that disagreed about the same named
  state on the same `StokesVector` type**:

  | | before | after |
  |---|---|---|
  | `polarization_to_stokes(polarization_circular_right())` | S3 = **-1** | S3 = **+1** |
  | `stokes_circular_right(1)` | S3 = +1 | S3 = +1 |

  `wave_polarization` was the one that was right: the Stokes convention is universally
  **S3 > 0 = right-circular**, and this library's own Mueller machinery agrees with it —
  `mueller_quarter_wave_horizontal()` applied to `stokes_diagonal_plus(1)` yields S3 = -1,
  the state that convention calls LEFT, which is what `stokes_circular_left` reports. So
  the Jones constructors in `wave_core` moved, not the Stokes ones.
  ⚠ **Neither suite could see it.** `tests/wave_core.tcyr` pinned S3 = -1 for "right" and
  `tests/wave_polarization.tcyr` pinned S3 = +1 for "right" — each self-consistent, both
  green, across a flat contradiction. A consumer reading circular handedness from
  `wave_core` gets the opposite sign from 2.4.8 on.

### Fixed

- ⛔ **`coating_reflectance` was missing an entire numerator term.** The single-layer Airy
  formula is `R = (a²sin²δ + p²cos²δ) / (b²sin²δ + c²cos²δ)`; the code computed the
  denominator's two terms and **only one of the numerator's**, dropping `p = nc(ni-ns)`.
  Measured against this file's own 1-layer TMM (MgF2 nc=1.38 quarter-wave on ns=1.52,
  designed 550 nm): **-60.9% at 400 nm**, -31.6% at 450, -8.0% at 500, **exact at 550**,
  -17.5% at 650, -29.9% at 700. Degenerate cases are worse than a percentage: a
  **zero-thickness coating returned 0.0** where the bare substrate reflects 0.042580 — a
  film of no thickness made the glass perfectly non-reflecting — and so did every
  half-wave (absentee) thickness. After the repair the two agree **to the last bit at
  every wavelength**, and t = 0 returns exactly `fresnel_normal`.
  ⚠ **550 nm is exact because a quarter-wave film has δ = π/2 there**, so cos δ = 0 and
  the missing term vanishes — and the suite's only cross-check against the TMM sampled
  **550 nm alone**. Its 400–700 nm sweep asserted only `0 <= R <= 1`, which the truncated
  formula satisfies everywhere. Third time in the 2.4.x audits that the right instrument
  was aimed at the one point that could not see the defect.
- ⛔ **`_cri_cct_refine` returned a clamped bracket endpoint, so Ra was wrong outside
  ~1630–11850 K.** A golden section cannot find a minimum outside its bracket — it returns
  the endpoint, silently. The ±3% bracket was sized from a measurement of McCamy's error
  ("worst 18.6 K at 2000 K, i.e. 0.93%") **taken only where the bracket already works**;
  McCamy's real error is **+601 K (+50.1%) at 1200 K** and **-5533 K (-22.1%) at 25000 K**.
  It reaches Ra, because below 5000 K a Planckian radiator IS its own CIE 13.3 reference
  and must score exactly 100:

  | blackbody | before | after |
  |---|---|---|
  | 1000 K | **15.589** | **99.999** |
  | 1200 K | 63.938 | 100.000 |
  | 1500 K | 95.300 | 100.000 |
  | 1600 K | 99.222 | 100.000 |
  | 1800–4800 K | 100.000 | 100.000 (unchanged) |

  The repair keeps the cheap bracket and **widens it only when the converged point lands on
  an endpoint**, which is the signal that the minimum is outside. Published Ra for the
  standard illuminants is unchanged: D65 99.992, A 100.000, F2 64.159, F11 82.834.
  ⚠ **The invariant that catches this was already in the suite and started at 2000 K** —
  above every temperature at which the defect appears. Right invariant, wrong sampling.
- ⛔ **`prescription_from_json`'s documented null crashed all seven of its own consumers.**
  The decoder is documented to return 0 on malformed input and `tests/hardening.tcyr`
  asserted exactly that — and nothing in `ray_system.cyr` guarded the handle, so the
  documented failure path **exited 139**. Reproduced end to end:
  `prescription_from_json("not json at all", 15, &e)` → 0, then `prescription_len` →
  SIGSEGV. All seven now guard: `prescription_len`, `prescription_is_empty`,
  `prescription_with_initial_medium`, `prescription_add_surface`,
  `prescription_to_trace_surfaces`, `prescription_to_paraxial_surfaces`,
  `find_system_properties`.
  ⛔ **And the 2.2.8 repair that fixed this exact defect for `Spd` asserted in its own
  comment that "null-guarding is already the library-wide convention — ray_core, ray_trace,
  ray_system and the wave_* accessors all do it".** That was false for `ray_system`: all
  five `== 0` tests in the file were alloc-result checks. The claim is struck; "the
  convention covers this" is a thing to CHECK, not to state.
- ⛔ **`spd_from_function` — `alloc(n * 8)` overflows before alloc sees it.** For large `n`
  the product wraps, alloc returns a tiny buffer, and the fill loop writes `n` elements
  through it. The `n < 2` check screened the low end and nothing screened the high end.
  Measured: `n = 2^61+1` → SIGSEGV; now returns 0 with `PK_ERR_INVALID_PARAMETER`. Same
  bound and shape as `_pat_dims_bad`, and pinned in `tests/hardening.tcyr` with the **same
  sentinel value** as the `pattern2d_new` row four releases above it.
- ⛔ **Four lazy-table consumers indexed an unguarded table.** The 2.3.8 sweep taught the
  builders to return 0 on allocation failure and guarded some callers; it missed
  `luminous_efficacy` (whose two siblings *both* carry the guard), `_cri_band_delta`,
  `_cri_tcs_xyz` and `_cri_planck_uv2`. Each is the SIGSEGV that sweep existed to remove.

### Added

- **`tests/wave_diffraction.tcyr`** — `coating_reflectance` vs the 1-layer TMM at **13
  wavelengths across 400–700 nm** at 1e-6 instead of one at 550 nm, plus the three
  degenerate thicknesses (0, half-wave, full-wave) that must all equal the bare substrate.
  Mutation-checked: restoring the truncated numerator fails 6 assertions.
- **`tests/spectral_cie.tcyr`** — the Planckian Ra = 100 invariant extended **down to
  1000 K** in 100 K steps, below the 2000 K floor that hid the clamp. Mutation-checked:
  reverting to the fixed ±3% bracket fails it.
- **`tests/wave_core.tcyr`** — ⭐ the cross-module handedness binding, whose absence *was*
  the defect: Jones and Stokes must agree on S3 for both circular states, and the
  quarter-wave plate is asserted as the third opinion.
- **`tests/hardening.tcyr`** — the `spd_from_function` overflow row and all seven
  Prescription null-handle rows; every one of the eight crashed before this release.

### Not exposed — what the sweep verified clean

- **spectral_core / photometry physics**: Planck's radiation constants, Wien's
  displacement, photon energy, `K_m` = 683, and the V(λ) table checked element-wise
  against the CIE ȳ table (they are the same function — a two-implementations check).
- **CIE module logic** beyond the CCT defect: Ra for the standard illuminants against
  published values (D65 → 99.992, A → 100.000, F2 → 64.159 vs ~64, F11 → 82.834 vs ~83),
  xyY round-trip, observer dispatch.
- **serialize**: the seven wire formats round-trip, and the one candidate defect raised
  against `lens_type_to_json` was **refuted** on verification.
- **The duplicate-formula sweep** cleared every other pair it examined, including the two
  independent Rayleigh phase functions in `atmosphere` and `pbr_advanced` and the six
  per-module epsilon constants.

### Deferred — filed with evidence, not fixed

Twenty lower-severity findings passed through unverified and are recorded in
`docs/development/roadmap.md` rather than repaired here. The substantive clusters: the
null-handle sweep finished above for `Prescription` has the **same shape for the Rgb/Xyz,
Medium, Polarization, Stokes, Sellmeier and Zernike decoder families** and for `ai.cyr`'s
two encoders; the photopic V(λ) table and `planck_radiance` have **no absolute value pin**
anywhere in the suite; and several shipped comments carry measurements taken against
superseded code. Each is a bite, and batching them into a release that already changes a
public sign would be exactly the "never batch large items" mistake CLAUDE.md names.

### Performance

**No change is claimed, and the one path that could have regressed was measured rather
than argued.** The CCT repair adds a widening loop, so the question is whether the common
path got slower. Counted directly by instrumenting `_cri_locus_dist2` in a copy of the
tree: **D65, F2 and illuminant A each take exactly 24 locus evaluations, the same 24 as
before** — the widening costs nothing unless it fires, and it fires only outside
1630–11850 K, which no benchmark uses (1000 K takes 72). 138 rows read median **+3.48%**,
mean +3.45%; `spectral/color_rendering_index` moved +5.7% and `spectral/cri_special` +2.3%,
both inside a suite-wide shift of that size on a box whose state moved between runs.

## [2.4.7] - 2026-09-22 — the wave and ray constants hold up; the documentation had drifted for four releases

Wave and ray constants audited, and then the whole documentation surface re-measured
rather than re-read. **No physics defect was found** — these are the modules 2.2.6–2.2.8
worked over hardest, and they check out on every analytic identity available. What was
wrong was the record: a comment table reporting a value the code does not produce, and
six stale counts in the architecture overview. Suite **6755 → 6757 assertions across 31
suites**, 0 failed. Reference coverage **414/414**. `cyrius audit` exits 0; fmt, lint,
`doc --check`, vet, deny clean; `deps --verify` 112/112; `#must_use` 428, 0 lost.

### Fixed — documentation

- ⛔ **`_fresnel_fg`'s accuracy table reported a value the code does not produce.** Its
  `x = 1.0` row read `C(1.0) after = 0.779893`, which is the **published** value copied
  into a column that reports measured output. Re-measured on the shipped function:
  **0.779292**, unchanged by the 2.2.6 repair, 6.0e-4 from published and inside A&S's
  stated 2e-3 bound. The other four rows are correct to the digit.
  ⭐ **And why it is unchanged is the part the wrong cell hid.** The defect was A&S
  coefficients applied to x²/x³/x⁴ instead of x — and **at x = 1 every power of x is 1**,
  so the wrong and right forms are arithmetically identical there. x = 1 was not a weak
  sample of that defect, it was a blind one. That completes the comment's own sentence
  about the suite sampling only x = 0, 1 and 10: x = 0 and x = 1 could not see it, and at
  x = 10 both forms had converged to the 0.5 asymptote.
- **`docs/architecture/overview.md` — every per-module assertion count was stale**, some
  by hundreds, having drifted since well before this release series: ray 593 → **599**,
  spectral 1691 → **2025**, wave 1568 → **1665**, lens 234 → **239**, pbr 865 → **1404**,
  atmosphere 373 → **378**, and the total 6684 → **6757**. `bridge`, `serialize` and `ai`
  were correct. Measured per suite, not estimated.
- **`README.md`** — the build block advertised 6684 assertions; now 6757.
- **The [2.4.4] entry said `ray_core`'s "13 `medium_*` indices"; there are 12.** Corrected
  in place. The README's own "12 materials" was right all along.
- **`examples/rainbow.cyr`'s header gave ~42.4 / ~40.5 deg** with no indication those are
  the published figures rather than the example's output, which is 42.33 / 40.33. Now
  states both. ⭐ **And the comparison is independent evidence for the 2.4.3 water
  repair**: with the pre-2.4.3 coefficients this example printed **42.11** for 650 nm and
  the fix moved it to **42.33**, toward the published 42.4. Nothing in that repair was
  fitted to a rainbow angle.

### Added

- **`docs/architecture/math.md` — the Seidel brackets, and the Rayleigh reference
  conditions.** The file stated `σ = (8π³/3)(n²-1)²/(N²λ⁴)` without saying that **n and N
  must describe the same air**, which is exactly the 2.4.5 defect; it now names standard
  air (15 °C, 101.325 kPa, n = 1.000277824 at 550 nm) and records that the textbook
  1.000293 is 0 °C. The Seidel section listed only the five symbols — for the
  most-repaired formulas in the library (2.2.6, 2.2.8, 2.4.6) — and now carries both
  brackets, the two textbook shapes that check them (best-form q = 0.7143, aplanatic
  q = 0.80 at n = 1.5), and the note that
  `lens_longitudinal_spherical_aberration` is S₁ at q = 0, p = -1 rather than a separate
  formula.
- ⭐ **A cross-module Airy pin (`tests/wave_airy.tcyr`).** prakash computes the Airy disk
  in two modules — `airy_first_zero` as an angular radius with the exact **1.2196705**,
  and `lens_airy_disk_radius` as a linear radius with the conventional **1.22** — and
  neither suite referred to the other. They describe one quantity, related by r = θf with
  N = f/D, so their ratio must be exactly 1.22/1.2196705 = 1.00027015 and nothing else.
  That is now asserted, along with the exact agreement of `rayleigh_criterion` (which uses
  the same rounded constant as lens). Mutation-checked: replacing `airy_first_zero`'s
  constant with 1.22 fails it.
- **Two tolerances tightened to the quantity they measure.** `R_p` at Brewster was pinned
  at `< 1e-3`; R_p at Brewster is not small, it is **zero** — that is the definition of the
  angle — and the code delivers 0.000000000000, so the bound is now 1e-12. `bessel_j1` was
  pinned at TOL3 against an approximation good to ~1e-7; now TOL6 against the published
  digits (J1(1) = 0.4400505857, J1(10) = 0.0434727462, the latter exercising the
  asymptotic branch the first does not reach).

### Not exposed — the wave and ray audit, which found no physics defect

Every value below was measured through the shipped functions.

- **`bessel_j1`** matches published J1 to 9 digits at x = 1, 2, 7, 10 and 20, and returns
  **0.000000000** at the first zero 3.8317059702.
- **Fresnel** gives exactly **0.040000000** at normal incidence for n = 1.5, Brewster at
  **56.309932°** (= arctan 1.5), R_s at Brewster **0.147928994** (= ((n²-1)/(n²+1))²), and
  **R_p = 0 to 12 decimals** there.
- **Zernike** polynomials are correctly Noll-normalised: Z(2,0) = ±√3 at ρ = 1 and 0,
  Z(4,0) = √5, Z(1,1) = 2, Z(3,1) = √8 = 2.828427125.
- **Malus** returns exactly 1, 0.5 and 0 at 0°, 45° and 90°.
- **AR coatings**: `ar_ideal_index(1, 1.52)` = **1.2328828** = √1.52 exactly; quarter-wave
  thickness for n = 1.38 at 550 nm = **99.6377 nm** = λ/4n exactly.
- **Fibre**: NA(1.4682, 1.4629) = **0.124639**, V = **2.06088** for a 4.1 µm core at
  1.55 µm (single-mode, below the 2.405 cutoff — which is the first zero of J₀, correct).
- **Fabry-Pérot** (finesse π√R/(1-R), coefficient 4R/(1-R)², Airy transmittance, FSR c/2nd
  and λ²/2nd, resolving power mF), **coherence** (λ²/Δλ), **interference**
  (a₁²+a₂²+2a₁a₂cos φ), **single/double slit** (sinc², 4·envelope·cos²) and the
  **Cornette-Shanks** and **Rayleigh** phase forms are all the standard published
  expressions.
- **The two Airy constants are deliberately different and both correct**: 1.2196705 is the
  exact first zero of J₁ divided by π, 1.22 is the conventional Rayleigh criterion. The new
  cross-module pin licenses exactly that 0.027% difference and no other.

### Performance

**No change is claimed.** This release changes one comment table, three test tolerances,
one example header and two documentation files — no shipped arithmetic at all. 138 rows:
median **+0.00%**, mean -0.90%, 3 rows past ±10%, all sub-20 ns.

## [2.4.6] - 2026-09-22 — the Seidel repair of 2.2.6 never reached the function thirty lines below it

PBR and lens constants audited. **PBR passes every check made** — all of it, on the
strongest instrument available for a BRDF — and gains the normalization pins those checks
imply. **The lens module had one real defect**, and it is the most uncomfortable kind: the
same bracket, already repaired twice, duplicated into a second function that neither repair
looked at. Suite **6727 → 6755 assertions across 31 suites** (`pbr_core` 453 → 466,
`pbr_advanced` 928 → 938, `lens` 234 → 239), 0 failed. Reference coverage **414/414**.
`cyrius audit` exits 0; fmt, lint, `doc --check`, vet, deny clean; `deps --verify` 112/112;
`#must_use` 428, 0 lost. No toolchain or dependency change.

### Fixed

- ⛔ **`lens_longitudinal_spherical_aberration` carried both halves of the 2.2.6 defect,
  four releases after 2.2.6 repaired them.** The function evaluates the same Seidel
  spherical bracket as `lens_seidel_coefficients` at q = 0, p = -1 — the equiconvex singlet
  with the object at infinity, as the Rust original's own comment says
  (`rust-old/src/lens.rs:502`). Its `inner` read `(3n+2)(n-1)/n`: **the p^2 term with the
  extra (n-1) that 2.2.6 removed**, and **no `n^2/(n-1)^2` constant at all** — the term
  2.2.6's note calls "absent entirely". The bracket came out

  | n | before | correct | factor |
  |---|---|---|---|
  | 1.5 | 2.1667 | **13.3333** | **6.15x** |
  | 1.6 | 2.5500 | 11.3611 | 4.46x |
  | 1.7 | 2.9235 | 10.0744 | 3.45x |
  | 1.8 | 3.2889 | 9.1736 | 2.79x |

  ⚠ **2.2.6 and 2.2.8 both audited this bracket and neither looked thirty lines down.**
  The two functions compute one quantity and were free to disagree, so they did. The repair
  writes `inner` with the same sub-expressions the Seidel bracket uses — the folded
  `n/(n-1)` square included — and the suite now pins them against each other.
  ⚠ **The suite could not have caught it.** The only assertion on this function was
  *"LSA increases with ray height"*, inherited from the Rust test of the same name, which
  holds for **any** positive bracket. Third instance of an inherited too-weak test in the
  2.4.x audits, after diamond's `< 0.02` and Schott's `< 0.002`.

### Added

- ⭐ **`tests/lens.tcyr` — the cross-check that finds it (234 → 239).** `LSA(h, f, n)` must
  equal `h^2 * S_I(n, f, 0, -1) / (2 phi)`, asserted at four refractive indices to a
  relative 1e-9, plus a value pin (`LSA(10, 100, 1.5) = 0.1`; the old bracket gave 0.01625).
  Mutation-checked: restoring the pre-2.4.6 bracket fails 5 assertions, and dropping only
  the `n^2/(n-1)^2` constant fails the same 5.
- **`tests/pbr_core.tcyr` — the NDF normalization, which the suite had no form of
  (453 → 466).** The defining property of a microfacet distribution is that
  `integral of D(h)*cos(theta_h) over the hemisphere = 1`. GGX and Beckmann are pinned at
  five roughnesses each. ⚠ This is exactly the integral the 2.2.6 GGX epsilon defect
  collapsed — D was 4.2x low at roughness 0.01 and eight orders low at 0.001 — and it was
  found by reading the code, because nothing asserted it. Now something does. Also: `F0`
  pinned against published normal-incidence reflectance for glass, water and diamond.
- **`tests/pbr_advanced.tcyr` — phase-function and PDF normalization (928 → 938).**
  Henyey-Greenstein at g = 0, 0.3, 0.76 and -0.5; the Rayleigh phase; the isotropic phase;
  the Charlie sheen NDF at three roughnesses; and the cosine-hemisphere PDF. A wrong `4pi`,
  a dropped `(1-g^2)` or a `16pi` written as `8pi` is invisible to "is it positive" and "is
  it symmetric", and cannot survive an integral.

### Changed

- **`lens_cardinal_points` — the sign convention is now stated.** Checked at 2.4.6 and
  correct, but previously unwritten: `ffd`/`bfd` are positive rightward from their
  vertices, while the two principal-plane fields are the **negative** of the usual
  "position from the vertex, positive rightward". For a symmetric biconvex lens
  (n = 1.5, R = +/-50, d = 5) the planes sit at +1.6949 from V1 and -1.6949 from V2, and the
  struct reports -1.6949 and +1.6949. Self-consistent, magnitudes correct — documented
  rather than changed, because the fields are public API.

### Not exposed — the PBR audit, which found nothing to repair

Every property below was integrated numerically from the shipped formulas.

- **GGX and Beckmann NDFs integrate to exactly 1.000000** at roughness 1.0, 0.8, 0.5, 0.3,
  0.2, 0.1 and 0.05.
- **Every phase function integrates to exactly 1.000000** over the full sphere: isotropic,
  Rayleigh, and Henyey-Greenstein at g = 0, 0.3, 0.76, -0.5 and 0.9. The **Charlie** sheen
  NDF satisfies the hemisphere-with-cosine contract to 1.000000 at four roughnesses, and
  the **cosine-hemisphere PDF** integrates to 1.000000.
- **`pbr_ior_to_f0`** reproduces published normal-incidence reflectance: 0.04000 for n = 1.5
  (glass/plastic), 0.02037 for water, 0.17197 for diamond.
- **The analytic split-sum** constants match Karis/Lazarov `EnvBRDFApprox` term for term:
  `r = (1-m, -0.0275m+0.0425, -0.572m+1.04, 0.022m-0.04)`,
  `a004 = min(r.x^2, 2^(-9.28 n.v)) r.x + r.y`, `A = -1.04a + r.z`, `B = 1.04a + r.w`.
- **Cook-Torrance**, the Smith/Schlick-GGX geometry remaps (direct `k = (r+1)^2/8`, IBL
  `k = alpha/2`), Lambert `albedo/pi` and the clearcoat and sheen forms are all the standard
  published expressions. The energy bound on the split-sum LUT is already asserted by the
  suite from 2.2.8.

### Not exposed — the rest of the lens module

- **Seidel spherical and coma reproduce both textbook singlet results**, which is the
  independent check 2.2.8 installed and it still holds: the best-form shape at
  `q = 2(n^2-1)/(n+2) = 0.7143` for n = 1.5, and the aplanatic (coma-free) shape at
  `q = 0.80`.
- **Depth of field** matches the classic worked case — 50 mm, f/8, CoC 0.03 mm, subject 5 m
  gives H = 10.42 m, near 3.39 m, far 9.53 m — and `far` goes to infinity **exactly** at the
  hyperfocal subject distance.
- **Cardinal points**: for the symmetric biconvex test lens, f = 50.8475, bfd = 49.1525,
  ffd = -49.1525, and the principal planes are symmetric at 1.6949 — the standard
  `-f(n-1)d/(nR)` positions.
- **Diffraction and MTF**: `1.22 lambda / D`, Airy radius `1.22 lambda N`, cutoff
  `1/(lambda N)`, and `(2/pi)(acos v - v sqrt(1-v^2))` are the standard forms; NA = 1/(2N)
  and FOV = 2 atan(sensor/2f) are correct. Petzval sum `1/(n f)` and radius `-1/S`,
  LCA = f/V, and the separated-lens forms are standard.

### Performance

**No change is claimed.** One bracket, in a function **no benchmark calls** — grepped:
`tests/prakash.bcyr` has 0 occurrences of `longitudinal_spherical`, and `lens/seidel_
coefficients` (which does exercise the bracket this one now matches) is untouched. 138 rows:
median **+0.00%**, mean +1.09%, 7 rows past +/-10%; every lens and PBR row that moved more
than 5% is a sub-20 ns row where one nanosecond of quantisation is 5-20%.

## [2.4.5] - 2026-09-22 — the atmosphere used two different airs in one formula; the CIE tables came through clean

Both modules audited against published references. **CIE passes on every check made** and
gains the pins those checks imply. **Atmosphere had one real defect**, and it is the kind
that no plausibility reading finds: `_atm_prefactor` and `_atm_n_s` each looked like a
textbook number, and they described air at two different temperatures. Suite **6713 → 6727
assertions across 31 suites** (`atmosphere` 367 → 378, `spectral_cie` 1313 → 1322), 0
failed. Reference coverage **414/414**. `cyrius audit` exits 0; fmt, lint, `doc --check`,
vet, deny clean; `deps --verify` 112/112; `#must_use` 428, 0 lost. No toolchain or
dependency change.

### Fixed

- ⛔ **`src/atmosphere.cyr` — the Rayleigh constants described air at two temperatures,
  and the formula squares one against the other.** `_atm_prefactor` is
  `(8pi^3/3)(n^2-1)^2/N_S^2`, built from **n_air = 1.000293** — the textbook index of air
  at **0 C**. `_atm_n_s` was **2.504e25 m^-3**, which is air at about **20 C**. Because
  `(n-1)` is proportional to number density, the two do not cancel, they compound. Both are
  now standard air (**15 C, 101.325 kPa**), the condition every published sea-level figure
  is quoted at.

  | at 550 nm | before | after | published |
  |---|---|---|---|
  | beta_R (uncorrected) | 1.2395e-5 /m | **1.0957e-5 /m** | 1.109e-5 (= 1.162e-5 / F_K) |
  | tau_R (uncorrected) | 0.10536 | **0.09313** | 0.09286 (Hansen & Travis / F_K) |
  | error vs published | **+11.8% / +13.5%** | **-1.2% / +0.3%** | — |

  Across the visible the repair moves the error from **+9.6% at 400 nm … +15.2% at 700 nm**
  to **-3.1% … +1.8%**. ⚠ The remaining residual is the model's own approximation, not a
  defect: the prefactor is wavelength-independent by construction while air's `(n-1)` varies
  about 2% across the band, so one `n` has to be chosen — 550 nm, because that is where
  published Rayleigh coefficients are quoted. Said at the constant so it is not "fixed"
  later.
  ⚠ **Nothing in the suite could have caught this.** Every atmosphere assertion touching
  these quantities was an order-of-magnitude range: `beta > 1e-6 && beta < 1e-4` spans two
  decades, `tau_r > 0.05 && tau_r < 0.2` spans four-fold. A 12% error is invisible to a
  range that wide, and 367 assertions passed over it.

### Added

- **`tests/atmosphere.tcyr` — 11 assertions (367 → 378).** `beta_R(550)` and `tau_R(550)`
  pinned against published figures at 3%, and `beta` additionally pinned at 1e-8 against
  the repaired model's own output so drift is caught in either direction; the King factor
  pinned at its computed 1.04909.
- ⭐ **The invariant that actually broke, pinned at its source.** `prefactor * 3 * N_S^2 /
  (8pi^3)` must reproduce `(n^2-1)^2` for the same air `N_S` describes. That single
  assertion states the relationship the two constants have to satisfy, rather than waiting
  to see it 12% downstream in beta.
  ⚠ **And it is the only pin that catches every mutant.** Reverting `N_S` alone (leaving
  the 15 C prefactor) puts beta 2.9% from published — **inside** the 3% band the published
  pin uses — so that mutant passes the physics assertion and fails only the invariant.
  Measured, not assumed: three mutants run, 4 / 2 / 4 failures, and the invariant is in all
  three.
- **`tests/spectral_cie.tcyr` — 9 assertions (1313 → 1322): the CMF normalization, which
  the suite had no form of.** CIE defines the three colour-matching functions to have equal
  integrals; at 5 nm over 380-780 nm each column of the 1931 table must sum to **21.3714**,
  and the 1964 columns must agree with each other. A table mis-scaled, truncated or
  corrupted in bulk passes "non-negative" and passes a single peak value, and cannot pass
  this. The same contract is also stated as an output — equal-energy illuminant E must come
  out at x = y = 1/3 — because that is how a consumer would notice it.
- ⚠ **`cyrlint` caught a silent-zero collision in the new CIE test code**: the block uses
  `cie_1964_table()` near the top of the file, and `t64` is already a global at line 252,
  so the name would have read zero at init. Renamed `t64norm`; the reason is in the file.

### Not exposed — the CIE audit, which found nothing to repair

Every figure below was recomputed from the shipped tables, not read off a comment.

- **CMF tables**: 1931 columns sum to **21.3716 / 21.3713 / 21.3715** (published 21.3714),
  y-bar peaks at exactly **1.0000 at 555 nm**, and equal-energy white lands on
  **0.33333, 0.33333**. The 1964, 2015 2-degree and 2015 10-degree tables are internally
  consistent on the same tests (sums 23.33, 22.61, 23.70; peaks 0.9991 / 0.9995 / 0.9998 at
  555 nm, all correct for their sampling).
- **Illuminant chromaticities**, integrated against the shipped 1931 table: D65
  **(0.31272, 0.32903)** — exact to five decimals; D50 (0.34568, 0.35851) vs published
  (0.34567, 0.35850); F2 (0.37207, 0.37512) vs (0.37208, 0.37529); F11 (0.38054, 0.37691)
  vs (0.38052, 0.37713). Worst deviation **2.2e-4**, in F11's y. The 2.2.7 repair of F2 and
  F11 holds.
- **White points** `xyz_d65_white` (0.95047, 1, 1.08883) and `xyz_d50_white`
  (0.96422, 1, 0.82521) are the published values exactly.
- **The sRGB matrix** matches IEC 61966-2-1 row for row, and — the check worth making —
  maps the D65 white point to linear RGB **(1.000000, 1.000000, 1.000000)**.
- **sRGB transfer constants** 0.0031308 / 12.92 / 1.055 / 0.055 / 2.4 are exact, and the
  two branches agree at the join to 3e-8 (12.92 x 0.0031308 = 0.04044994 against
  1.055 x 0.0031308^(1/2.4) - 0.055 = 0.04044991).

### Not exposed — the rest of the atmosphere module

- **Kasten & Young (1989) air mass**: constants 0.50572 / 96.07995 / -1.6364 are exact, and
  the function returns **1.00000 at the zenith and 37.920 at the horizon**, the published
  horizon value.
- **Rayleigh phase** `3(1+cos^2)/(16pi)` and **Cornette-Shanks** are the standard normalized
  forms; the suite already integrates the Rayleigh phase to 1.
- **Mie constants** (beta_M 21e-6 /m, H_M 1200 m, g 0.76) and **H_R 8500 m** are the
  conventional sky-model values from the graphics literature rather than measurements, and
  are left as they are — they are a modelling choice, not a physical constant.
- ⚠ **The King factor is 0.12% high and is NOT repaired.** `rho_n = 0.0279 + 0.000174/l^2`
  gives F_K(550) = **1.04909** where Bodhaine et al. (1999) give **1.0478**. The constant
  term alone (0.0279) would give 1.04806, which is closer — but the 0.000174 wavelength
  coefficient could not be verified against a primary source, and changing a formula because
  removing a term happens to improve one wavelength is fitting, not correcting. The
  disagreement is now pinned in the suite at its computed value with the published figure
  named beside it, so it is recorded rather than hidden.

### Performance

**No change is claimed.** Two constants; the arithmetic is unchanged. 138 rows: median
**+0.00%**, mean -0.79%, 3 rows past +/-10%. The atmosphere rows are flat — the five that
consume the repaired constants directly (`rayleigh_cross_section`,
`rayleigh_scattering_coefficient`, `optical_depth_rayleigh`, `king_factor`,
`mie_phase_cornette_shanks`) all read **+0.0%**, and `sky_color_rgb`'s +4.2% is a 35 ns move
on an 826 ns row with no reachable change behind it.

## [2.4.4] - 2026-09-22 — the coefficient sweep the SF11 typo turned into: two more real defects, and the cross-check that could have caught one all along

What started as a one-digit fidelity repair became a full re-derivation of every dispersion
preset in the library, because the SF11 slip is not the interesting kind. **Two genuine
defects came out of it** — `schott_bk7`'s `a3` and `cauchy_fused_silica`'s `b` — and one of
them had a purpose-built detector in the suite the whole time, set a hundred times too
loose. Suite **6699 → 6713 assertions across 31 suites** (`ray_dispersion` 69 → 83), 0
failed. Reference coverage **414/414**. `cyrius audit` exits 0; fmt, lint, `doc --check`,
vet, deny clean; `deps --verify` 112/112; `#must_use` 428, 0 lost. No toolchain or
dependency change: cyrius 6.6.6, hisab 3.2.1, ganita 1.2.6.

⭐ **Every finding here came from making two independent models of the same material agree**,
not from re-reading tables. prakash carries a Sellmeier fit and a Schott power series for
N-BK7, and a Cauchy pair and a Sellmeier fit for fused silica. Those pairs are a metrology
instrument: the two must agree to within their model error, and when they do not, one of
them is wrong. Both defects below were invisible to any "is this number plausible" reading
and obvious the moment the pair was compared.

### Fixed

- ⛔ **`schott_bk7` — `a3` had a zero inserted**: `0.000200816` for a catalogued
  `0.00020816`. It put the Schott series **2.1e-5** off the Sellmeier fit of the same glass
  at the d-line (9.5e-5 at 400 nm) and its Abbe number at **64.41** against a catalogued
  **64.17**. Corrected, the two models agree to **1.7e-6** across 400–700 nm and n_d lands
  on **1.51680** exactly.
  ⛔ **The detector already existed and was set to `TOL_002`.** `Schott BK7 ~ Sellmeier BK7`
  is in the suite, inherited from the Rust archive's `test_schott_bk7_matches_sellmeier`
  (`assert!((n_schott - n_sellmeier).abs() < 0.002)`) — **a hundred times the defect it was
  built to find**, at one wavelength. Right instrument, wrong setting, for the whole life of
  the port. It is now `TOL5` (1e-5) at five wavelengths.
- ⛔ **`cauchy_fused_silica` — `b` was the material's n_d, not its Cauchy constant.** It read
  `1.4580`, which is fused silica's refractive index at the d-line; the Cauchy `b` is the
  asymptotic index and is always *below* n_d. The giveaway sits three lines above it:
  `cauchy_bk7` has `b = 1.5046` against BK7's n_d of 1.5168, correctly different. Adding
  `c/l^2` on top of n_d double-counts the dispersion, so this returned **n_d = 1.46825
  against a true 1.45846** — an **0.0098** error, and the suite's assertion was
  `~1.458 +/- TOL_02`, **twice too wide to see it**. Replaced with a least-squares refit to
  this file's own verified Malitson Sellmeier set over 400–700 nm: `b = 1.4483`,
  `c = 0.00351`, worst |dn| **1.7e-4** across the band (BK7's pair manages 1.0e-4), n_d
  within 1e-5. Inherited from the archive, which labelled it "approximate" — 0.0098 is not
  approximate, it is wrong.

### Fixed — fidelity, below the instrument

Neither of these changes an answer anyone can measure; both are made because the source is
cited and the transcription does not match it.

- **`sellmeier_sf11` — `b1` `1.73759626` → `1.73759695`** (catalogued). Worth **2e-7** in n.
- **`sellmeier_sapphire` — three slipped digits restored** to Malitson & Dodge: `c2`
  `0.01421826` → `0.01423826` and `b3` `5.3414822` → `5.3414021` (digit transpositions),
  `c1` `0.00527925` → `0.005279925` (a rounding). Worth **3.3e-5** in n. `b1` and `b2`
  already matched the published set exactly, which is what identified the other four as
  slips rather than a different source.
- ⚠ **`sellmeier_sf11` is N-SF11, and prakash's own doc line said "SF11".** The two glasses
  share n_d = 1.78472 but not their Abbe numbers — N-SF11 is 25.68, SF11 is 25.76 — and
  this set answers 25.68. The Rust archive labelled it `N-SF11`; the doc comment prakash
  added at 2.4.1 dropped the prefix, and **the suite pinned SF11's 25.76 at a tolerance of
  1.0, loose enough that it never had to choose between the two glasses**. Doc line and
  Abbe pin now both say N-SF11 / 25.68. The function name is unchanged — it is public API,
  and a prefix is not worth a breaking rename.

### Added

- **`tests/ray_dispersion.tcyr` — 14 assertions (69 → 83), and three loose ones tightened.**
  The Schott cross-check moved `TOL_002 → TOL5` and one wavelength → five, plus an n_d pin;
  Cauchy fused silica moved `TOL_02 → TOL3` and gained two cross-checks against the
  Sellmeier set for the same glass; N-SF11 gained an n_d pin and a `TOL_05` Abbe pin;
  sapphire gained its **first value assertions of any kind** (it had only a "reasonable"
  range check).
- ⭐ **Four literal-level regression pins, added because the mutation check demanded them.**
  Reverting SF11's `b1` passed **all 79** assertions — 2e-7 is below any tolerance a physics
  assertion can honestly carry — and reverting sapphire's trio was caught only by its new
  Abbe pin. So the two fidelity repairs are pinned at the coefficients themselves, at
  `TOL8`, and are labelled in the file as regression pins rather than physics checks. Both
  reverts now fail (1 and 4 assertions respectively).
  ⚠ Stated plainly because the alternative is worse than useless: a fidelity repair with no
  test that can see it is a repair that silently reverts.
- **Mutation results for the two real defects**: Schott `a3` reverted → 4 failures; Cauchy
  fused silica reverted → 3. ⚠ Note which pins did *not* fire: the `Schott BK7 n_d = 1.51680`
  pin at TOL4 survives the `a3` revert (2.1e-5 miss inside a 1e-4 band), and the 0.70 um
  cross-check survives it too. The four that catch it are the cross-checks at 0.40 um, F, d
  and C. A pin that passes a mutant is not a pin; the suite now records which is which.

### Fixed — stale comments, found by a lint rule that was already reporting them

- **Five "untracked deferral" notes, and four of them described work that had shipped.**
  `cyrius lint` reports untracked deferral language on a separate non-failing counter, so
  these sat in plain sight: `tests/{ray_dispersion,ray_system,spectral_core}.tcyr` and
  `tests/wave_core.tcyr` each said *"serde roundtrip deferred to the bayan bite"* — but
  `tests/serialize.tcyr` roundtrips all seven serde types, **including** the
  SellmeierCoefficients, Prescription, Rgb and Polarization those four files were deferring.
  The fifth, `tests/hardening.tcyr:95`, read *"The two cases 2.2.4 recorded and deferred"*
  directly above the assertions that 2.2.5 added to pin them. All five now say where the
  coverage is, or that it landed. **Project-wide untracked deferrals: 5 → 0.**

### Not exposed — checked rather than assumed

- **All six Sellmeier presets, the two Cauchy pairs, the Schott series and the three
  Fraunhofer wavelengths were re-derived.** BK7 (Sellmeier and Cauchy both) and fused silica
  (Sellmeier) reproduce catalogue values exactly and needed nothing; the Fraunhofer set
  (0.58756 / 0.48613 / 0.65627 um) is correct; Herzberger and Conrady ship no presets, only
  evaluators, and the Herzberger `0.028` constant is the standard one.
- **`ray_core`'s 12 `medium_*` indices** are all standard sodium-D values (air 1.000293,
  quartz 1.544, sapphire 1.77, polycarbonate 1.585, …). Nothing to repair.
- **`ray_fresnel`'s four `complex_*` metals**, checked by a quantity the n/k pair implies and
  the literature publishes directly — normal-incidence reflectance
  `R = ((n-1)^2 + k^2)/((n+1)^2 + k^2)`: gold 0.788, silver 0.981, copper 0.600,
  aluminium 0.921, against published 550 nm figures of ~0.76 / 0.98 / 0.62 / 0.92. All four
  inside the spread between published datasets. ⚠ Not a clean bill: the presets do not name
  which dataset they come from, and gold and copper are not the Johnson & Christy values.
  Left alone rather than swapped for numbers no better attested.
- **`wave_polarization`'s four birefringent materials** are exact textbook pairs (calcite
  1.6584/1.4864, quartz 1.5443/1.5534, rutile 2.616/2.903); mica is muscovite, biaxial and
  documented as approximated by a uniaxial pair.
- **Not re-derived in this bite**, and named so the boundary is visible: the CIE tables and
  illuminants (audited at 2.2.7, where F2 and F11 were replaced from CIE 15:2004), the
  atmosphere constants, and the PBR and lens modules.

### Performance

**No change is claimed.** Six constants; the machine code is the same shape. Unlike 2.4.2
and 2.4.3, benchmarks here *do* exercise two of the repaired presets — `ray/schott_n_at`
and `ray/cauchy_n_at` run `schott_bk7` and `cauchy_bk7` — and both read **+0.0%**
(24 → 24 ns, 7 → 7 ns). 138 rows: median **+0.00%**, mean +1.12%, 5 rows past ±10%, all of
them sub-100 ns.

## [2.4.3] - 2026-09-22 — water's Sellmeier fit was missing its infrared term, which is where the dispersion lives

The open item 2.4.2 filed, taken as its own bite. `sellmeier_water` shipped Daimon &
Masumura's first three terms with the **IR term dropped**, which cost ~0.0014 in n
across the whole visible band and **17% of the dispersion**: V_d read 65.1 for water,
whose published value is ~55.7. Suite **6691 → 6699 assertions across 31 suites**
(`ray_dispersion` 61 → 69), 0 failed. Reference coverage **414/414**. `cyrius audit`
exits 0; fmt, lint, `doc --check`, vet, deny clean; `deps --verify` 112/112; `#must_use`
428, 0 lost. No toolchain or dependency change: cyrius 6.6.6, hisab 3.2.1, ganita 1.2.6.

⭐ **The reference was recovered by over-determination, not by recall.** The four-term
D&M coefficient set this repair needed had to be right before anything could be fitted
to it, and a first transcription of its `A1` was wrong (`5.684027565e-1`). What caught
it: with the other three terms held fixed, each of three independent published water
indices — n_F 1.33712, n_d 1.33304, n_C 1.33114 — was solved individually for the `A1`
it demanded, and all three agreed on **0.56743 ± 0.00003**, against a recalled 0.56840.
Three equations, one unknown, and they converged on `5.674277366e-1`. The corrected set
then reproduces all four anchor values to **2e-5**. A single anchor would have been a
guess; three agreeing is a measurement.

### Fixed

- ⛔ **`sellmeier_water` — the infrared term was missing** (`src/ray_dispersion.cyr`).
  Water's visible dispersion is set by two UV resonances *and* an IR resonance at
  3.27 um; the preset carried three UV terms and no IR term, so it was systematically
  high and far too weakly dispersing.

  | at | before | after | published |
  |---|---|---|---|
  | n_F (0.48613 um) | 1.33780 | **1.33712** | 1.33712 |
  | n_d (0.58756 um) | 1.33418 | **1.33303** | 1.33304 |
  | n_C (0.65627 um) | 1.33266 | **1.33114** | 1.33114 |
  | V_d | 65.08 | **55.68** | ~55.7 |

  ⚠ **Terms 1 and 3 are D&M verbatim; term 2 is prakash's own, deliberately.** D&M is a
  **four**-term fit and `SellmeierCoefficients` holds three, so D&M's two adjacent UV
  resonances (135 nm and 162 nm) are carried by one least-squares merged term at
  138.3 nm. Measured: the merged set tracks the published four-term curve to
  **3.5e-6 in n** across 380–780 nm — three orders of magnitude inside the error being
  repaired. The source comment says so at the coefficients, so that term is not later
  "restored" from the paper as a transcription slip.
  ⭐ **The alternative was widening the struct to four terms.** That moves public API
  (`sizeof`, the accessors, every preset) for a minor bump, to buy 3.5e-6. Measuring
  the merge first is what made this a patch; recorded as a constraint in the roadmap.
- **`examples/rainbow.cyr` had been printing the defect for six releases.** Its
  dispersion analysis read `n(red, 656nm) = 1.332670`, `n(blue, 486nm) = 1.337806`,
  `delta n = 0.005136`; it now reads **1.331147 / 1.337129 / 0.005981** against a
  published 1.33114 / 1.33712 / 0.00598. ⚠ The examples compile against
  `dist/prakash.cyr`, not `src/`, so this output does not move until the bundle is
  regenerated — a `src/` fix alone leaves the example printing the old numbers.

### Added

- **`tests/ray_dispersion.tcyr` — 8 assertions (61 → 69), replacing one.** The defect's
  entire cover was a single `Water n_d ~ 1.333` at TOL_005, **4x wider than its own
  0.0011 miss**. Now: three value pins at n_F / n_d / n_C at the new **TOL4 (1e-4)**,
  11x tighter than that miss; an Abbe pin at 55.7 ± 1.0; the n_F > n_d > n_C ordering;
  and three band-edge pins (n at 380 nm and 780 nm inside (1.32, 1.35), falling across
  the band) that exist because this repair introduces a resonance at 3.27 um which the
  old coefficients did not have — they pin that it stays outside the visible.
  ⭐ **Mutation-checked, both ways.** Restoring all six old literals kills all three
  value pins and the Abbe pin (4 failed / 69). Isolating the actual defect — swapping
  only the IR term back for D&M's third UV term — kills those four **and both band-edge
  pins** (6 failed / 69).
  ⚠ Note the asymmetry, since 2.4.2 recorded the opposite result for diamond: here the
  band-edge invariants **do** discriminate against the isolated defect but **not**
  against the full old coefficient set, which happens to land inside the band. An
  invariant's discriminating power is per-mutant, and the only way to know is to run it.

### Changed

- **Every Sellmeier preset now carries an Abbe pin.** Both 2.4.x coefficient defects sat
  within ~0.4% on n_d while being 8.9 (diamond) and 9.4 (water) out on V_d. A preset's
  index can look right while its dispersion is badly wrong, and only the Abbe number
  asked. Recorded as a constraint in `docs/development/roadmap.md`.
- **roadmap** — the water item is closed and the `2.4.x — patch` bucket is empty again,
  so the section is removed; the two constraints this bite established (the struct's
  three-term boundary and the Abbe-pin rule) are kept under *Constraints established by
  measurement*, which is what that section is for.

### Fixed — documentation defects found in the file being edited

- **The bucket table listed `2.4.x` for BOTH patch and minor**, which is not a SemVer
  classification of anything. Introduced at 2.4.1, when the patch row moved 2.3.x →
  2.4.x and collided with the minor row already there. Patch is 2.4.x, minor is 2.5.x.
- **"with one exception stated in item 2" pointed at nothing.** No row in this file
  states a dependency on another; the clause is present unchanged in `11eb34c`, so it
  predates the 2.4.x renumbering rather than being broken by it. Removed.

### Performance

**No change is claimed, and none is possible.** The change is six constants inside
`sellmeier_water`, and **no benchmark references that preset** — grepped:
`tests/prakash.bcyr` has 0 occurrences, and every dispersion row (`ray/sellmeier_n_at`,
`ray/abbe_number`, `ray/prism_*`) benches `_bk7`. The 138 rows read median **−3.68%**,
mean −3.82%, 17 rows past ±10%, which is very nearly the mirror image of the **+3.12%**
median 2.4.2 recorded 35 minutes earlier against an unreachable change of its own. Two
successive whole-suite excursions of ±3% with no reachable code change in either is the
box, and is exactly what `CLAUDE.md` says not to read as a signal. Recorded, not claimed.

## [2.4.2] - 2026-09-22 — the diamond Sellmeier coefficients were never squared, and the test tolerance was wide enough to hide it

One physics fix, taken as its own bite. `sellmeier_diamond` has shipped the Peter (1923)
resonance constants **unsquared** since the port, putting n_d at 2.4074 against a published
2.4175 and — the larger error — the Abbe number at **64.2** for a stone whose published
V_d is **55.3**. Suite **6684 → 6691 assertions across 31 suites** (`ray_dispersion`
54 → 61), 0 failed. Reference coverage **414/414**. `cyrius audit` exits 0; fmt, lint,
`doc --check`, vet, deny clean; `deps --verify` 112/112; `#must_use` 428, 0 lost. No
toolchain or dependency change: cyrius 6.6.6, hisab 3.2.1, sakshi 2.5.2, ganita 1.2.6.

⚠ **This is the seventh member of the 2.2.6 class, and it arrived the same way.** The
wrong literals are character-for-character identical in the deleted Rust archive
(`git show 524a7aa^:rust-old/src/ray/dispersion.rs`: `b1: 4.335_8, c1: 0.010_6,
b2: 0.306_0, c2: 0.017_5`) — **and so is the `< 0.02` test tolerance that passed them**.
The port was faithful; the physics was wrong before it. "It matches Rust" remains no
evidence at all.

### Fixed

- ⛔ **`sellmeier_diamond` — four wrong coefficients** (`src/ray_dispersion.cyr`).
  `c1` and `c2` hold the resonance wavelengths **squared** everywhere else in this file
  (fused silica stores `0.0684043^2` as `0.0046791482`; sapphire `0.0726631^2`); diamond
  stored `0.0106` and `0.0175`, which are neither `0.1060`/`0.1750` nor their squares
  `0.011236`/`0.030625` — the decimal point had moved as well. `b2` was `0.3060` for a
  published `0.3306` (transposed digits) and `b1` `4.3358` for `4.3356`. Now Peter (1923)
  as published, fit validity 0.225–0.665 um, which contains all three Fraunhofer lines.

  | at | before | after | published | source |
  |---|---|---|---|---|
  | n_F (0.48613 um) | 2.42278 | **2.43554** | 2.4354 | H-beta |
  | n_d (0.58756 um) | 2.40738 | **2.41749** | 2.4175 | He d |
  | n_C (0.65627 um) | 2.40087 | **2.40991** | 2.4099 | H-alpha |
  | V_d | 64.21 | **55.30** | 55.3 | — |

  Verified at one further point away from the Fraunhofer set: 0.5893 um (the sodium D
  line), where diamond's index is independently and very widely quoted as **2.4173** —
  computed 2.4173. A second probe at 0.2265 um was dropped from this record rather than
  reported: the only figure available to check it against came from the same Peter fit,
  so it would have been the formula agreeing with itself.

### Added

- **`tests/ray_dispersion.tcyr` — 7 assertions (54 → 61), and the old one replaced.**
  The defect's whole survival was a single assertion sampling a single wavelength at a
  tolerance 2x its own error, which is the failure mode `CLAUDE.md` names. Now: three
  **value** pins at n_F / n_d / n_C against published figures at TOL3 (0.001); one Abbe
  pin at 55.3 ± 1.0, the statistic no assertion in this file had ever asked of diamond;
  and the **invariants pinned separately** — n_F > n_d > n_C, plus monotonic fall from
  0.30 → 0.45 → 0.60 um.
  ⭐ **Mutation-checked, one literal at a time.** Restoring `c1` alone, `c2` alone, `b2`
  alone, or all four, each kills all three value pins and the Abbe pin (4 failed / 61).
  ⚠ **And the result that is worth writing down: the two monotonicity assertions do NOT
  discriminate here** — wrong resonance constants still sit below the visible, so n still
  falls across it, and all four mutants leave those two green. They are pinned for the
  sign/ordering class, not this one. Recorded in the test file itself so nobody reads
  four green invariants as four independent checks.

### Not exposed — the other five presets were re-derived, not assumed

The roadmap row for this bite said to check the archive first, "since the other five
Sellmeier presets were not re-derived here and may share the source." They do share it.
All six were recomputed at the three Fraunhofer lines and against published n and V_d:

| preset | n_d computed | published | V_d computed | published | verdict |
|---|---|---|---|---|---|
| BK7 | 1.51680 | 1.51680 | 64.17 | 64.17 | exact — Schott N-BK7 as catalogued |
| SF11 | 1.78472 | 1.78472 | 25.68 | 25.68 (N-SF11) | correct |
| Fused silica | 1.45846 | 1.45846 | 67.82 | 67.8 | exact — Malitson 1965 |
| Sapphire | 1.76816 | 1.76817 | 72.37 | ~72.2 | correct (o-ray) |
| Water | 1.33418 | 1.33304 | **65.08** | **~55.6** | ⛔ **wrong — filed** |
| Diamond | 2.41749 | 2.41750 | 55.30 | 55.3 | fixed here |

- ⛔ **`sellmeier_water` is wrong and is NOT fixed here.** Its three terms are the first
  three of Daimon & Masumura (2007) with the **IR term dropped**, which costs about
  −0.0014 in n across the visible: n_d 1.33418 vs 1.33304, and a 17% dispersion error
  (V_d 65.1 vs ~55.6). `examples/rainbow.cyr` prints it — `n(red, 656nm) = 1.332670`
  against a published 1.33114. Not fixed in this release for a reason that is more than
  scope discipline: **D&M is a four-term fit and `SellmeierCoefficients` holds exactly
  three**, so the repair is a choice between refitting and widening the struct, and that
  choice deserves its own bite. Filed in `docs/development/roadmap.md`. Its test
  assertion is left passing at TOL_005 — deliberately, and now carrying a ⚠ comment
  saying so, because silently tightening it would turn the suite red on a known defect
  this release is not repairing.
- **Two false alarms, resolved by measuring rather than by trusting the reference.** SF11
  and sapphire first read as defects against recalled n_F / n_C figures. Recomputing
  V_d from the coefficients — 25.69 and 72.37, both matching catalogue — showed the
  recalled numbers were the error, not the coefficients. The only real discrepancies are
  transcription-level and below the instrument: SF11's `b1` is `1.73759626` where Schott
  publishes `1.73759695` (7e-7, worth ~1e-7 in n) and sapphire's `c2`/`b3` differ from
  Malitson in the 5th digit (worth 1e-5 in n). Neither is a defect; both are recorded
  here so the next audit does not re-open them.
- **`medium_diamond()` is unaffected** — it is a flat n = 2.417 at the sodium D line,
  independent of the Sellmeier path, and correct.

### Performance

**No change is claimed, and none is possible.** The change is four constants inside
`sellmeier_diamond`, which **no benchmark calls** — `ray/sellmeier_n_at` benches BK7
(`tests/prakash.bcyr:169`). 138 rows nonetheless read median **+3.12%**, mean +3.76%,
with 11 rows past +10%; the 2.4.1 comparison run was taken seven hours earlier on a box
in a different state, and a uniform whole-suite shift of that size with no reachable code
change is exactly the band `CLAUDE.md` says is not a signal. Recorded, not claimed.

## [2.4.1] - 2026-09-22 — cyrius 6.6.6, hisab 3.2.1, and a doc gate that had never read the CIE module

Toolchain **6.6.4 → 6.6.6** (crossing 6.6.5), hisab **3.1.1 → 3.2.1**, sakshi **2.5.2**
unchanged (still its latest tag), and the vendored `lib/` re-synced to the 6.6.6 stdlib
snapshot (which carries ganita **1.2.5 → 1.2.6**). Suite **6684 assertions across 31
suites**, 0 failed, and the assertion output is **byte-identical** between the two
compilers — only the compiler's own bookkeeping lines differ. Reference coverage
**414/414**. `cyrius audit` exits 0, `deps --verify` reads **112/112**, and the
`#must_use` gate holds at **428** with the grep count agreeing.

⛔ **90 PUBLIC FUNCTIONS HAD NO DOC COMMENT, AND EVERY RELEASE SINCE THE PORT REPORTED
"docs complete".** Two independent defects in 6.6.4's `cyrdoc` hid them, and the pin bump
is what surfaced both:

1. **It took a `#must_use` line as the doc comment.** 6.6.5's changelog records that
   cyrdoc "took a `#inline` / `#must_use` line above a fn for its doc comment". prakash
   puts `#must_use` on every pure function — 428 of them — so under 6.6.4 the docs stage
   was structurally unable to see an undocumented pure function. The shape it hid is the
   run of one-line presets under a single group comment (`medium_*`, `sellmeier_*`,
   `stokes_*`, `biref_*`, `illuminant_*`, `cie_*_table`, the physical constants): cyrdoc
   credits only the function directly beneath the comment, and every sibling in the run
   was bare. The 73 outside `spectral_cie.cyr` — presets, constructors (`rgb_new`,
   `trace_ray_new`, `spd_new`, …) and the `*_n_at` evaluators alike — were all invisible
   for this reason.
2. **It read the first 64 KB of a file and stopped.** `src/spectral_cie.cyr` is 140,741
   bytes; **34 of its 35 public functions sit past byte 65,536** — the entire XYZ / SPD /
   illuminant / CRI API from `observer_cmf` (byte 66,349) onward — and 6.6.4's cyrdoc
   never read one of them. All 17 of this file's undocumented functions are in that tail.
   6.6.6's cyrdoc reads the whole file and now reports the tail clean.

⚠ **The gate said "ok: docs complete" at 2.3.0, 2.3.x and 2.4.0, and each of those entries
repeated it.** Every one of those claims was made by a tool that could not have found the
gap. The count is reported here as measured — `cyrius doc --check` over `src/*.cyr` under
6.6.6, before the fix — rather than inferred from what the gate used to say.

### Fixed

- **91 one-line doc comments** across 11 files (the 90 flagged, plus `spec_visible_min_nm`,
  which had been credited only by the `# ── Physical constants` section header above it).
  Presets state their value and units (`# Calcite (negative uniaxial): n_o = 1.6584,
  n_e = 1.4864.`), dispersion evaluators state their formula (`# Conrady index at
  wavelength_um: n0 + a/l + b/l^3.5.`), constructors state what they take and that they
  return 0 on allocation failure. Every line went ABOVE the attribute block, never between
  `#must_use` and its `fn` — the attribute-theft rule cuts both ways, and
  `scripts/check-must-use.sh` confirms 0 lost. Five lines that ran past 100 columns were
  wrapped into the two-line `#` form the files already use. `cyrius fmt --check`, `lint`
  and `doc --check` are clean on every file; the assertion output did not move.

### Changed

- **cyrius.cyml** — `cyrius = "6.6.6"`, `[deps.hisab]` `tag = "3.2.1"`. The comment block
  now records that 3.2.1 pins 6.6.6 / sakshi 2.5.2 / ganita 1.2.6 itself, and hisab's
  newly stated floor — **hisab ≥ 3.1.0 needs cyrius ≥ 6.6.3** (`public struct` +
  `#derive`), which 3.2.1 is the first release to say; prakash has satisfied it since
  2.3.0 moved both pins at once.
- **lib/** — re-vendored against the 6.6.6 snapshot: **28 files changed, 1 new**.
  ⚠ **`lib/alloc_cx.cyr` is a NEW file** (the cx-backend allocator arm that `alloc.cyr`
  now includes) and must be `git add`ed with this release — the lock already carries its
  hash, so CI's `deps --verify` fails on it if it is left untracked. The 6.6.5 aarch64
  syscall peer moved `SYS_UNLINKAT` 35 → 263, which is why 6.6.5 says re-run
  `cyrius deps` at the bump — done. ⚠ **The re-vendoring sequence matters and the obvious
  one leaves the lock wrong:** `cyrius deps` locks the declared `[deps] stdlib` set, then
  `cyrius lib sync --full` also moves the six tracked-but-undeclared files (flags, mabda,
  regex, regression, sankoch, sys) whose hashes the lock had just recorded at their OLD
  contents — `deps --verify` read **106/112** at that point. A second `cyrius deps` re-locks
  them; the sequence is `deps` → `lib sync --full` → `deps` → `deps --verify`.
- **cyrius.lock** — 112 deps locked (was 111), 2 commit-pinned (hisab `4a06313` @ 3.2.1,
  sakshi `119698f` @ 2.5.2 unchanged), trailing `cyrius	6.6.6`.
- **dist/** — both bundles regenerated at v2.4.1 (`wc -l`: `prakash.cyr` 10786 → 10880,
  `prakash-ai.cyr` 11030 → 11126); the only content change is the doc lines. `.deps` sidecars
  re-synced after `distlib` — **19 folds base, 28 ai** — and unchanged; the raw inference
  still emits the inverted 29 / 26 that `docs/architecture/overview.md` records. The core
  bundle passes CI's TLS-free symbol grep.
- **README / CLAUDE.md / CONTRIBUTING / overview.md / ci.yml** — pin and tag references
  moved to 6.6.6 / 3.2.1 / 2.4.1; CONTRIBUTING's "lint exits 0 with warnings" note now
  says it was re-verified at 6.6.6 (see below); the CI "Resolve dependencies" comment no
  longer hard-codes a hisab tag (it still said 2.11.1, three hisab pins ago).
- **roadmap** — the pre-bump "Moving the cyrius pin to 6.6.6" analysis is deleted (the
  bump is done; its checks are recorded below), and one new patch-class item is filed:
  the `sellmeier_diamond` defect found while documenting it (see *Found, not fixed*).

### Not exposed — checked rather than assumed

- **6.6.6's struct-shape refusals** (copying between different struct types; by-value
  struct parameters over 8 B now deep-copied) and the **SIMD-return refusal** cannot fire:
  every prakash struct is a heap layout — `alloc(sizeof(X))` + derived accessors — with
  zero by-value struct parameters, initializers or struct-to-struct assignments, and the
  one SIMD primitive in use (`f64v_scale`) is memory-form. Confirmed by building and
  running the suite, not by the grep.
- **6.6.6's new global-redeclaration error** — no global `var` in `src/` is declared twice.
- **The 6.6.6 `O_APPEND` / `O_TRUNC` Windows fix** — prakash has no PE target and uses
  neither flag outside vendored `lib/`. Non-event.
- **ganita 1.2.6's `f64_pow`** — measured directly through a scratch probe (deleted):
  `f64_pow(0, 2) = +0.0`, `f64_pow(0, 0) = 1.0`, `f64_pow(0, -2) = +inf`, bit-for-bit
  what 1.2.5 gave, so `_prk_pow`'s zero-base branch stays a redundant pin. 1.2.6's new
  `f64_cbrt` and restructured `ganita_mat_inv` are not called by prakash.
- **hisab 3.2.1** — `num_fft` / `num_ifft` keep the 3.0 `Result` contract
  (`tests/wave_pattern.tcyr` pins both arms); the `RayVec3` ≡ `HVec3` layout contract in
  `tests/hisab_interop.tcyr` holds through 3.2.0's `m3_mul_vec3` / `hvec2_new` rewrites.
  hisab's own record that "no live consumer has built a 3.x" was false because of prakash
  (2.3.0, 2026-09-15); 3.2.1 corrects it.
- **`cyrius lint` still exits 0 with warnings at 6.6.6** — re-verified against a file
  producing two `warn` lines (`trailing whitespace`, `tab character`): rc 0. The stdout
  grep in CI and CONTRIBUTING remains the load-bearing condition.
- **The 6.6.5 bench harness's min-above-mean artefact** (hisab's 3.2.1 filing: fixed
  `bench_batch` windows under the new resolution bar) — **0 of 138** prakash rows show
  `min > avg`; prakash drives the harness through `bench_run`, which grows each window
  from the measured per-op cost (`_bench_chunk_for`) until it clears the bar that a fixed
  `bench_batch` window can sit under.
- **The build's oversized-local diagnostic changed shape, not substance.** 6.6.4 printed
  `note: oversized array local kept in shared global (not per-thread)`; 6.6.6 prints
  `warning:lib/sigil.cyr:25118:12: array local over the per-fn frame budget gets STATIC
  storage` — the same 256 KB `var buf[262144]` in vendored sigil (reached only through
  `tls_native`, i.e. the ai bundle), now with a location. Upstream's; `lib/` is not edited.
  The other two build diagnostics (`undefined function 'sys_uname'`, large static data) are
  unchanged, and every test binary reports 56 more unreachable fns — stdlib growth.

### Found, not fixed — filed in the roadmap

- ⛔ **`sellmeier_diamond` ships the wrong coefficients.** Noticed while writing its doc
  line: the resonance terms are stored **unsquared** (`c1 = 0.0106`, `c2 = 0.0175` are the
  Peter 1923 resonance *wavelengths* 0.1060 / 0.1750 um, not their squares) and
  `b2 = 0.3060` should be 0.3306. Measured: n_d = **2.4074** vs the literature 2.4175,
  n_F 2.4228 vs 2.4355, n_C 2.4009 vs 2.4099 — an Abbe number of ~64 for a material whose
  published value is ~55. The suite's one value assertion, `Diamond n_d ~ 2.417`, carries a
  tolerance of **0.02** and passes the defect. Not fixed here: this release changes no
  physics, and the fix wants its own bite with a tightened assertion and an Abbe pin.

### Performance

**No change is claimed.** 138 rows, same box, two runs 15 minutes apart, both in the
`floor_subtracted` regime (timer floor 361 ns under 6.6.4, 339 ns under 6.6.6): median
**+0.00%**, mean −0.48%, **13 rows past ±10% — every one of them a sub-100 ns row** where
one nanosecond of quantisation is 10–20% (`spectral/wien_peak` 10 → 8 ns, `wave/coating_
reflectance` 90 → 102 ns). That is the documented noise band, not a signal, and it matches
hisab's own 6.6.4 → 6.6.6 measurement (+0.00% median over 80 rows). The 6.6.5 harness now
prints its tick alongside the floor (`tick 340ns`); `scripts/bench-history.sh`'s regime
detection keys on the floor banner and was unaffected. ⚠ Both runs sit in
`bench-history.csv` against the same commit, `11eb34c` (the tree was uncommitted), and the
CSV has no toolchain column: the **07:34:30Z** run is 6.6.4, the **07:49:29Z** run is 6.6.6.

## [2.4.0] - 2026-09-15 — spd_from_function, and the roadmap's implementation for it was wrong

First minor since 2.3.0: one new public entry point. Suite **6586 → 6684
assertions across 31 suites**, 0 failed. Reference coverage **414/414**.
`cyrius audit` exits 0.

⛔ **CORRECTION, AND IT REACHES BACK THROUGH THE WHOLE 2.3.x LINE.** Every
assertion count reported in entries 2.3.0 through 2.4.0 was **inflated by the
number of suites**. `cyrius tests` prints a per-suite line
(`N passed, 0 failed (N total)`) and then one suite-level line
(`31 passed, 0 failed`) with no `(N total)`; the command used to total them,
`grep -E '^[0-9]+ passed' | awk '{s+=$1}'`, matched both and added the suite count
to the assertion count. So each figure in those entries is **too high by the suite
count at the time** — 29, 30 or 31. The true count today is **6684 across 31
suites**, not 6715. Corrected here; the released entries are left as written, with
this note as the record. The right filter requires the total in parentheses:
`grep -E '^[0-9]+ passed, [0-9]+ failed \([0-9]+ total\)$'`.
⚠ Found by a documentation audit that re-measured the README's own claim rather
than reading it, which is the only reason a number nobody doubted got checked.

### Added

- ⭐ **`spd_from_function(fp, start_nm, end_nm, n, err_out)`** — build an `Spd` by
  sampling a continuous spectral function at `n` wavelengths from `start_nm` to
  `end_nm` inclusive. `fp` is the address of a one-argument function taking a
  wavelength in nm; the step is `(end_nm - start_nm) / (n - 1)`, so the last
  sample lands exactly on `end_nm` and `spd_end_nm` agrees. This is **prakash's
  first `fncall` site** — no function in `src/` previously took a callback.

### Fixed — a design error in the roadmap, caught before it shipped

- ⛔ **The roadmap specified this feature wrongly for six releases, and building it
  as written would have produced silently wrong photometry.** The row read: *"build
  an SPD from a continuous spectral function via hisab `calc_integral_gauss5` —
  the one place hisab's quadrature would genuinely fit."* **It does not fit. This
  function point-samples and must not integrate.** Three independent lines of
  evidence, each checked against the tree rather than reasoned about:

  1. `_spd_integrate` — the CIE method prakash implements — computes
     `sum(power[i] * cmf[i]) * 5`. That is a rectangle rule whose `power[i]` is the
     value **at** 380 + 5i nm and whose trailing `* 5` **is** the bin width. The
     samples are points; the integral is applied once, by the consumer.
  2. `spd_blackbody` already builds an `Spd` from a continuous function
     (`planck_radiance`) and **point-samples** it at 81 wavelengths. An integrating
     `spd_from_function` would have disagreed with the function directly beside it.
  3. Measured: D65 reads exactly **100.0** at 560 nm — its definitional
     normalisation point — and `spd_to_xyz(D65)` gives **(0.3127, 0.3290)** against
     the published chromaticity. Both hold only under point sampling.

  ⚠ **Why this would have been hard to notice.** A bin integral over a 5 nm step is
  about **5×** a point sample, and `spd_to_xyz` normalises by X+Y+Z — so the
  CHROMATICITY of a quadrature-built SPD would have looked **correct** while every
  absolute photometric quantity was 5× wrong. Colour right, brightness wrong, no
  error reported.

### Added — tests

- **tests/spectral_cie.tcyr** — 98 assertions, aimed at the semantics rather than
  the plumbing. `spd_from_function` with a Planck callback must reproduce
  `spd_blackbody` **bit-for-bit across all 81 samples**, and `spd_to_xyz` of both
  must agree exactly. ⚠ Plus the 5× trap pinned directly: a constant-2.0 spectrum
  must store **2.0** per sample, not `2.0 * step`. Mutation-verified — multiplying
  by the step (the quadrature error) fails the bit-identity rows immediately.
  Full error contract covered: null `fp`, `n < 2`, `end_nm <= start_nm`.

### Changed — documentation audit

Every document verified against the tree rather than read for plausibility. Three
were actively wrong, not merely stale.

- ⛔ **README's quick-start did not build.** Its `[deps] stdlib` list omitted
  `sakshi`, `bayan`, `syscalls` and `io`, so a consumer following the front door
  got `undefined variable 'SK_TRACE'` and a failed link. Replaced with
  `dist/prakash.deps` verbatim and confirmed: the README's own example now
  compiles, `OK (969120 bytes)`. Also added the `[deps.hisab]` block with a note
  that it is needed **only** for the four 2D-FFT entry points — without it the
  bundle still builds and everything else links.
- ⛔ **CONTRIBUTING documented a gate that does not gate.** It told contributors
  `cyrius lint "$f"` "fails on a `warn` line". **It exits 0** — verified at 6.6.4
  against a file with two warnings — so the documented local loop passed code CI
  then rejects, the exact hazard `CLAUDE.md` flags. Rewritten to grep stdout the
  way CI does, plus the five CI steps it was missing (`deny`, `doc --check`,
  `check-must-use.sh`, the TLS-free grep, `cyrius audit`). Also corrected: CI runs
  on `main` and PRs, **not** on every push.
- ⛔ **`docs/development/cyrius-port-plan.md` deleted.** A finished plan whose
  status still read *"planning complete, scaffolding underway"* four minors after
  the port closed, carrying 23 current claims about an API prakash does not have —
  `ganita_mat_svd`, hisab's `cx_*`, `sandhi_http_post`, `sakshi_info`, bayan
  value-tree encoding, `src/constants.cyr` — and advice to prefer `hvec3_*` that
  `ray_core.cyr` explicitly documents against with measurements. Recover with
  `git show 2.4.0^:docs/development/cyrius-port-plan.md`. Its citation in
  `cyrius.cyml` was replaced with the load-bearing fact that comment should have
  carried: the `[lib]` order IS the concatenation order, because nothing in `src/`
  includes anything.

- **docs/architecture/overview.md** — eleven current claims corrected. ⛔ *"Every
  module includes `error.cyr`"* was **flatly false**: no file under `src/` contains
  an `include` at all, only `src/main.cyr`. The CIE tables were described as
  precomputed static data when they are 21 lazily-built memoised allocations —
  the very thing `prakash_reset_caches()` exists to manage. Bit-fidelity to Rust
  was stated unqualified despite 2.2.6 deliberately diverging at six sites. Counts
  and the serialize row updated; the ai `.deps` inference re-measured at **26**
  (was 25 at 2.3.0 — the extra leaf is `fnptr`, from `spd_from_function`'s
  `fncall1`). The dated 6.5.33 measurements are history and were left alone.
- **docs/research/physics-completeness-audit.md** — a re-verification banner
  replaces a status header that was five months and four minors out of date.
  Thirteen capabilities it lists as missing have shipped. ⛔ Three claims describe
  things prakash does not have in any form (the bijli Gaussian-beam/ABCD
  re-exports and Mie solver, removed in 1.2.0). ⛔ And two are **worse** than it
  says: §13 is marked IMPLEMENTED though the 3×3 polarization matrix was never
  built — what shipped uses the **real** Fresnel coefficients, not the complex
  ones — and `lens_mtf_polychromatic` is a real weighted mean carrying no phase,
  not the coherent vector sum §5 specifies.
- ⭐ **`docs/architecture/math.md` needed no correction.** All ~90 formulas were
  checked against the functions implementing them and every one matches, including
  the two subtle cases: the GGX importance-sampling arctan form is equivalent to
  the code's cos-θ form, and the iridescence OPD is consistent with the code's
  half-phase plus cos(2d). The 2.2.6/2.2.8 physics repairs are all reflected.

### Fixed — the gate that was not watching what it claimed

- ⛔ **`pattern2d_new` lost its `#must_use` in 2.3.3 and nothing noticed for six
  releases.** A public constructor returning a handle callers must check. It was
  stranded when `_pattern2d_new_uninit` was inserted above it.
  ⚠ **`scripts/check-must-use.sh` could not have caught it: the gate baselines
  against a COMMIT, so a loss predating the gate (2.3.6) is inherited as normal.**
  It surfaced only by reconciling the gate's count against a raw grep — they read
  425 and 428. That reconciliation is now documented in `CLAUDE.md` as the check.
- ⛔ **And the gate had a blind spot that made it wrong about three more.** It
  matched `#must_use` only on the line immediately above a function, but the
  attribute binds **across comments and blank lines** — verified against cycc,
  which warns on a discarded result in every such form. `pbr_fresnel_schlick`,
  `_ray_snell_3d_out` and `_pattern2d_new_uninit` were therefore untracked: the
  gate would not have reported them losing the attribute either. Lookback widened;
  the selftest gained four cases including a negative control (a real statement
  between attribute and function DOES end the run). Grep and gate now agree at
  **428** for the first time.
- A duplicate `#must_use` on `_pattern2d_new_uninit`, from the same 2.3.3 edit.

### Changed

- **docs/development/roadmap.md** — the `spd_from_function` row is closed, and the
  quadrature premise is recorded as refuted rather than silently dropped. hisab's
  `calc_integral_gauss5` remains unused by prakash; the 2.1.2 finding that hisab's
  quadrature does not apply to any prakash path now holds for **all** of them.

## [2.3.9] - 2026-09-15 — benchmark parity: 39 rows to 138, and the item was overstated by a third

Closes the last 2.3.x row. Suite **6617 assertions**, 0 failed. `cyrius audit`
exits 0.

### Added

- ⭐ **99 new benchmark rows — `tests/prakash.bcyr` goes 39 → 138.** Every live
  prakash function that the pre-port Rust suite benchmarked now has one. Written
  per module with real fixtures, each row run before it was accepted.
  Coverage by module: wave 27, pbr 26, ray 25, spectral 23, lens 22,
  atmosphere 11, serialize 3, bridge 1.

  **Baseline recorded on a quiet box: 138 rows, 100 of them new.** Of the 38 that
  existed before, median **+0.00%** and one past ±10% —
  `atmosphere/rayleigh_cross_section` at 9 → 11 ns, a two-nanosecond move on the
  smallest row in the suite, which read 8 → 9 last release. ⚠ Oscillating, not
  drifting, and claimed as nothing. A median of exactly zero is the expected
  result: 2.3.9 adds rows and removes one attribute, and changes no code path.

  ⚠ **The roadmap's framing of this item was wrong, and the correction is the
  useful part.** It said "180 Rust benches against 42 here; 131 subjects
  uncovered", treating every Rust bench NAME as a missing subject. Resolved
  against the current tree: **21** were already covered under a different name,
  **~58** no longer map to anything — removed features, or input-variants of a row
  that already exists (`bessel_j1_large` is `bessel_j1` at a different x,
  `air_mass_horizon` is `atm_air_mass` at the horizon) — and **101** were real
  gaps. Overstated by about a third, the same way the serialize row was.

- ⭐ **`wave_polarization` and `wave_coherence` were never included in the
  benchmark file at all**, so the entire Mueller calculus and every coherence
  function were unbenchmarkable — not merely unbenchmarked. Found because the new
  rows would not link. Both now included.

### Fixed

- ⛔ **`_ser_sb_f64` carried `#must_use` while all 15 of its call sites discard
  the result.** cycc warns at every one; ⚠ **`cyrius lint` does not report that
  class**, so it only appears under `cyrius build`/`bench` and went unnoticed
  through 2.3.4 and 2.3.5. The attribute was also inconsistent with its
  neighbours — none of the 26 `str_builder_add_cstr` calls in the same file checks
  its return either, and the failure mode is OOM inside a str_builder, which
  nothing on that path handles. Attribute removed.
  ⚠ **`scripts/check-must-use.sh` flagged this removal, exactly as designed**, and
  this entry is the re-baselining its error message asks for. It is the first
  intentional removal since the gate landed in 2.3.6.

### Notes on method

- ⚠ **Two mistakes in assembling this, both mine, both caught before they shipped.**
  Splicing the per-module fixture initialisers immediately after `alloc_init()`
  put them **before** the existing fixtures they derive from — `linear_srgb_to_xyz(_rgb)`
  ran against a null `_rgb` and SIGSEGVed the whole suite. Bisected by adding one
  module group at a time; the agents' code was correct, the placement was not.
  And splicing the new bench functions immediately before `fn main()` landed them
  between `main`'s doc comment and `main` — **the fifth instance of the insertion
  hazard this cycle**, caught in seconds this time because 2.3.6's gate and the
  docs stage both fire on it.
- Every new row was checked for the failure mode that matters here: a benchmark
  whose arguments trip an error guard measures the guard, returns early, and still
  prints a plausible time. **No row reads below 5 ns**, which is the floor an
  early return would sit at on this host.

## [2.3.8] - 2026-09-15 — the rest of 2.3.x: scratch caches, the last unchecked allocs, and what a call actually costs

Closes every remaining 2.3.x item in one release. Suite **6608 → 6617 assertions
across 31 suites**, 0 failed. `cyrius audit` exits 0.

### Performance

- ⭐ **The 2D diffraction path reuses its scratch buffers.**
  `diffraction_pattern_2d(64×64)` **99,352 → 32,792 bytes/call (−67.0%)**,
  `diffraction_pattern_circular(32)` **33,304 → 8,216 (−75.3%)**,
  `psf_from_wavefront(32×32)` **25,112 → 8,216 (−67.3%)**. Bit-identical across
  18 interleaved calls that force a cache grow.
  ⚠ **No time change, and none is claimed** — this is a leak fix. Under an
  allocator that never frees, the bytes are permanent.

  ⛔ **THREE SEPARATE CACHES, AND THAT IS NOT A STYLE CHOICE.** `grid`, `aperture`
  and `col_buf` are all simultaneously live at the bottom of
  `psf_diffraction_limited → diffraction_pattern_circular → diffraction_pattern_2d
  → _pat_fft2d`. Collapsing them into one pool was measured to corrupt **silently**:
  993 of 1024 wrong cells with `col_buf` on `grid`, 1024 of 1024 with `aperture` on
  `grid`, both returning `PK_ERR_NONE`. The two `grid` sites may share one cache —
  they are never live together — and nothing beyond that may.
  ⚠ Both zero-fill loops are kept and are load-bearing: the power-of-two pad and
  unlit pupil cells come from the fill alone. Dropping them as "the cache is
  already zero" passes call 1 (a fresh `alloc` is kernel-zeroed) and fails calls 2
  and 3 — the 2.3.3 `pattern2d_new` shape again.
  ⛔ **This narrows thread safety** and the narrowing is documented, not hidden: a
  per-call `alloc()` was safe for concurrent callers because `_threads_active` is
  process-wide, so a *consumer* spawning a thread arms `alloc()`'s lock. These
  caches are not safe that way. See `docs/guides/allocation.md`.

### Fixed

- ⛔ **The last 10 unchecked `alloc()` stores are gone — `src/` now has zero.**
  `var t = alloc(1944); store64(t + 0, …)` with no guard, in `spectral_cie.cyr`
  (8) and `spectral_photometry.cyr` (2): the 2.0.2 class CLAUDE.md names by name.
  All 85 alloc sites in `src/` are now guarded.
- **And the callers propagate, so a guard does not merely relocate the crash.**
  That objection is why 2.3.7 deferred this. `cie_cmf_at`, `luminous_flux` and
  `luminous_flux_scotopic` indexed the returned table without checking it, so a 0
  return would have faulted at the first index instead of at the store. Each now
  returns the sentinel it already uses for a degenerate input — `xyz_new(0,0,0)`
  and `0.0` respectively. `_spd_integrate` already guarded `cmf == 0`, so
  `spd_to_xyz` was covered.

### Added

- ⭐ **`docs/guides/allocation.md`** — what every public entry point costs, and
  the two ways to reclaim. ⚠ **prakash never frees and nothing in the docs said
  so**, let alone what a call consumes permanently, so a consumer could not size
  its own usage. Per-call bytes for 13 entry points, the exact retained formulas
  (`8n² + 24` for both pattern builders), and the one trap that matters:
  `alloc_reset()` **must** be followed by `prakash_reset_caches()` or every colour
  value silently goes to zero. Every figure re-verified against the tree before
  publishing — `trace_surface` 128 on a hit and **0** on a miss,
  `diffraction_pattern_2d(64×64)` 32,792 against a predicted 32,792.
- **tests/wave_pattern.tcyr** — a cache-reuse suite that runs the nested path, a
  size change forcing a grow, and a repeat of the original input, then checks a
  *previously returned* Pattern2D is untouched. ⚠ A test calling each entry point
  once would pass with all three caches aliased, because the first call is the one
  that cannot alias. Mutation-verified: collapsing the caches fails it.

### Not done — and why

- **Benchmark parity with `rust-old/`** stays open and stays gated. Its own text
  says to port only if a specific regression needs the resolution; bulk-porting
  138 scalar micro-benchmarks would add noise to `bench-history.csv` without
  changing a decision. It is the only 2.3.x row left, and deliberately so.

## [2.3.7] - 2026-09-15 — the only way to reclaim memory silently corrupted every colour value

Works the 2.3.x scratch-buffer row, and the investigation turned up two live
defects that mattered more than the leak it was about. Suite **6603 → 6608
assertions across 31 suites**, 0 failed. `cyrius audit` exits 0.

### Fixed

- ⛔ **`alloc_reset()` silently zeroed every cached optics table, and it is the
  ONLY reclaim path a consumer has.** prakash never frees — the bump allocator
  has no free — and exposes no teardown, so a long-running consumer's only option
  is the stdlib's `alloc_reset()`. That scrubs the heap while prakash's **21**
  lazily-built tables keep pointers into it.

  Reproduced at the public API: **`cie_cmf_at(555)` returns y_bar = 1.0 before
  `alloc_reset()` and 0.0 after** — no error, no crash. ⚠ 555 nm is the photopic
  peak, which is **1.0 by definition**, so `spd_to_xyz`, `luminous_flux` and the
  whole CRI computation silently produced garbage for any consumer that tried to
  reclaim memory. The trap was invisible: the correct move (reset, then keep
  using prakash) is exactly what breaks it.

  **`prakash_reset_caches()`** now forgets all 21 so the next call rebuilds from
  the compiled-in constants. It is a forget, not a free — prakash cannot free, and
  that is why a consumer reaches for `alloc_reset()` in the first place.
  ⚠ Its placement in `spectral_photometry.cyr` is forced by bundle order, not
  taste: 19 tables live in `spectral_cie` and 2 here, and `distlib` concatenates
  cie first, so this is the earliest module that can see both sets. Noted in the
  source so a later reader does not "tidy" it somewhere more obvious and break the
  build.

- ⛔ **`pbr_integrate_brdf_lut` reported SUCCESS on allocation failure.** Both its
  24-byte scratch allocations were guarded `if (v == 0) { return 0; }` — in a
  function whose success code **is** 0. A failed allocation returned `PK_ERR_NONE`
  **without writing `out`**, so the caller read stale memory as a valid split-sum
  result. Every other guard in the same function returns
  `PK_ERR_INVALID_PARAMETER` correctly.
  The scratch is stack-local now, which deletes the failure path rather than
  correcting its return code — there is no allocation left to fail. Bit-identical
  across 110 LUT points and both error paths; **48 → 0 bytes/call**.
  ⚠ **No time change** (8.03 vs 8.03 µs). This is a correctness and leak fix. It
  matters because the function runs once per LUT texel, so a 128×128 LUT leaked
  ~786 KB under an allocator that never frees.

### Performance

- **`multilayer_rt` 480 → 448 ns (−6.8%)**, 80 → 48 bytes/call — its two 16-byte
  s/p scratch slots are stack locals. Bit-identical across 36 layer/angle
  configurations and both error paths.
  ⚠ **It is the only small-scratch site that moves the clock, and that is now
  measured rather than assumed.** `alloc(16)` costs 6.4–7.5 ns here, so removing
  one or two can only register on a row whose baseline is a few hundred ns. The
  five CRI sites are the biggest *byte* win available (1,528 → 1,224 B/call,
  −19.9%) and measured **+0.04% / +0.24%** on the clock — i.e. the stack-local arm
  was marginally slower. Left alone.

### Added

- **`wave/multilayer_rt` benchmark row** (894 ns at a 3-layer stack). ⚠ The
  function optimised above **had no row**, so the suite could show nothing for it —
  the same measurement gap 2.3.4 found on `spd_to_json`. Added so the row that was
  optimised is the row that is measured.
  ⚠ For the record, the suite comparison for this release is **median +2.26% with
  one row past ±10%** — `atmosphere/rayleigh_cross_section` 8 → 9 ns, a one-nanosecond
  move on an eight-nanosecond row, claimed as nothing. That flatness is the
  expected result: 2.3.7 is correctness and leak work, and its one timing change
  was in a function the suite did not cover.

### Not done — measured, and deliberately deferred

- ⚠ **The Tier 1 wave_pattern caches are NOT shipped**, though they work. A
  grow-only cache cuts `diffraction_pattern_2d(64×64)` from 99,352 to 32,792
  B/call (−67%), bit-identical. Three reasons to wait, all measured:
  ⛔ **The leak is only 3× better, and the process still dies.** The returned
  `Pattern2D` is never freed either, so caching removes 67–75% of the volume and
  nothing else. Under a 2 GiB limit, `diffraction_pattern_2d(128,128)` survives
  **4,752 calls today and 14,326 cached — exactly 3.01×**.
  ⛔ **One shared cache corrupts, and three buffers are simultaneously live.**
  Demonstrated: 993 of 1024 cells wrong with `col_buf` on `grid`, 1024 of 1024
  with `aperture` on `grid` — both returning `PK_ERR_NONE`. It needs three
  distinct caches, or two if the `grid` sites share.
  ⛔ **The existing zero-fill is load-bearing and a single-call test cannot see
  it.** Removing it as "the cache is already zero": call 1 differs in 0 cells
  (a fresh alloc is kernel-zeroed, hiding it), calls 2 and 3 differ in 64 of 64.
  The same shape as 2.3.3's `pattern2d_new`.
  ⚠ **And it would add read-write shared state to a library.** prakash already
  keeps module-scope state, but those are write-once memos where a race is benign;
  a per-call scratch cache is not. `_threads_active` is process-wide, so a
  *consumer* spawning a thread arms `alloc()`'s lock — making today's per-call
  allocation thread-safe exactly where a cache would not be.

- ⚠ **10 lazy caches still store through an unchecked `alloc()`** — the 2.0.2
  class CLAUDE.md names by name (`var t = alloc(1944); store64(t + 0, …)` with no
  guard; 76 of 90 alloc sites in `src/` do guard). Not fixed here because a guard
  alone **relocates** the crash rather than removing it: the callers do not check
  the returned table either, so `_cie1931()` returning 0 faults at the first index
  instead of at the store. The real fix is caller-side propagation across the CIE
  surface, which is its own bite. Filed with that finding attached.

## [2.3.6] - 2026-09-15 — the tracer stops boxing, and a four-times-repeated mistake becomes a gate

Implements the `trace_surface` change 2.3.5 designed. Suite **6597 assertions
across 31 suites**, 0 failed. `cyrius audit` exits 0.

### Performance

- ⭐ **`trace_surface` makes ONE allocation instead of five.** It built the
  normal, the refracted direction, the hit point, the after-ray and the `TraceHit`
  header separately — 128 bytes across five calls, twice per `trace_sequential`
  and 38 times per `spot_diagram`. They now share a single carved block:
  `[TraceHit][hit_point][normal][after dir][after ray]`.

  Measured same-binary, arms interleaved, 3 rounds: **plane 183 → 139 ns
  (−24.0%)**, **sphere 232 → 187 ns (−19.5%)**. `trace_sequential` 470 ns and
  `spot_diagram` 14.6 µs on the new path.

  ⚠ **This buys TIME, not memory.** The block is the same 128 bytes the five
  objects occupied, so allocation VOLUME is unchanged — 128 B/call, 11,304 B per
  `spot_diagram`, identical either way. The roadmap row used to argue this as leak
  reduction; it is not, and now says so.

- ⭐ **TIR allocates 80 bytes rather than 128**, because a totally-internally-
  reflecting hit has no transmitted ray. Knowing that *before* allocating is what
  required splitting Snell's law: **`_ray_snell_3d_out`** answers through caller
  slots, taking the normal as three scalars rather than a boxed `RayVec3`, so the
  block can be sized after the TIR decision. Public `ray_snell_3d` is unchanged —
  it is now a wrapper that boxes what the new form returns through slots.

  ⛔ **The fix the roadmap originally prescribed was ILLEGAL and would have
  corrupted silently.** It said "a caller-supplied flat buffer", per CLAUDE.md's
  rule — but `trace_sequential` retains every hit in the vec it returns and
  `_trace_recursive_inner` hands `best_hit`'s hit_point to `TraceSegment`s that
  outlive the trace. A reused buffer aliases them: demonstrated, both entries of
  the returned vec became the same pointer and the first surface's hit was
  destroyed, with no error code. **CLAUDE.md's caller-buffer rule assumes the
  caller owns the lifetime, and no caller in `src/` does.** A fresh block per call
  keeps lifetimes bit-for-bit what they were.

  ⚠ **Bit-exactness verified over 167 dumped values**, comparing raw f64 bits
  against the old implementation: 140 `trace_surface` cases (4 surface types × 7
  ray heights × 5 angles), a 9-point TIR sweep, 5 `trace_sequential` composites
  and all 19 of `spot_diagram`'s SpotPoints — **0 differences**. The aperture
  reject and geometric miss still allocate **0 bytes**, which any fix had to
  preserve.

  ⭐ **The suite corroborated all three tracer rows, in the predicted direction and
  magnitude.** Clean box, suite median **−0.77%**: `ray/trace_surface`
  **187 → 148 ns (−20.9%)**, `ray/trace_sequential` **554 → 465 ns (−16.1%)**,
  `ray/spot_diagram` **16.7 → 15.1 µs (−10.0%)**. The design predicted −25.7% /
  −14.4% / −8.4% from a same-binary A/B; the realised figures bracket those. Rows
  off the tracer path did not move.

  ⭐ **And a noise call from 2.3.5 was vindicated.** That release recorded
  `spectral/wavelength_to_rgb` at **+19.05%** (42 → 50 ns) and explicitly declined
  to call it a regression, on the grounds that nothing had touched
  `spectral_core.cyr` and 8 ns sits inside this host's documented spread. It reads
  **−16.00% (50 → 42 ns)** this release — oscillating between the same two values,
  which is what noise does and what a regression does not. Left unclaimed in both
  directions.

### Added

- ⭐ **`scripts/check-must-use.sh` — a gate for a mistake I made four times.**
  `#must_use` binds to the declaration that FOLLOWS it, so inserting a function
  between an existing one and its doc block rebinds the attribute and leaves the
  original bare. It happened in 2.3.1 (`atm_sky_radiance_single_scatter`), 2.3.4
  (`rgb_to_json`) and again here (`ray_snell_3d`) — **twice after the hazard was
  written into CLAUDE.md as a rule.**

  ⛔ **Nothing else detects it.** `cyrius lint` is clean either way; `cyrius audit`
  notices only when the DOC comment happens to travel with the attribute, and
  reports it as *"undocumented"*, never as a lost attribute. ⚠ And a COUNT is not
  enough — add one function while another loses its marker and the total is
  unchanged — so the script compares the **set of names** against a base ref. It
  ships with a `--selftest` that includes a negative control: a function inserted
  into the gap must NOT be reported as carrying the attribute. Wired into CI, and
  mutation-verified by reproducing the exact 2.3.6 mistake, which it names.

  A rule violated four times is not a control. This is.

### Changed

- **CLAUDE.md** — the insertion hazard now points at the gate rather than asking
  the reader to remember. **docs/development/roadmap.md** — the `trace_surface`
  row closed.

## [2.3.5] - 2026-09-15 — the remaining six serializers, and why 2.3.4's number was the small one

Finishes what 2.3.4 started: all seven `*_to_json` functions now emit straight
into a `str_builder` instead of building a bayan value tree. Suite
**6576 → 6589 assertions across 31 suites**, 0 failed. `cyrius audit` exits 0.

### Performance

- ⭐ **All six remaining serializers rewritten, measured same-binary with
  interleaved arms:**

  | function | tree | str_builder | Δ |
  |---|---|---|---|
  | `lens_type_to_json` | 463 ns | **41 ns** | **−91.2%** |
  | `prescription_to_json` (6 surfaces) | 32.075 µs | **21.019 µs** | −34.5% |
  | `medium_to_json` | 1.665 µs | **1.094 µs** | −34.3% |
  | `rgb_to_json` | 2.943 µs | **2.341 µs** | −20.5% |
  | `sellmeier_to_json` | 6.845 µs | **5.586 µs** | −18.4% |
  | `polarization_to_json` | 3.973 µs | **3.241 µs** | −18.4% |

  `prescription_to_json` also drops **4,376 → 1,480 bytes/call (−66%)**, which
  under a never-freeing bump allocator is permanent consumption reclaimed.
  `lens_type_to_json` was 5 allocations and 463 ns to produce one of **two
  constant strings**; it is now a single `str_from` of a literal.

  ⭐ **The CSV suite corroborated it on a verified-quiet box** (load 0.91): suite
  median **+0.50%**, mean +1.21%, and `serialize/rgb_to_json` **2,894 → 2,325 ns
  (−19.66%)** against the same-binary figure of −20.5%.
  ⚠ **An earlier run of this same comparison was DISCARDED, not recorded.** It was
  taken while five verification agents were still compiling — load average 2.97 —
  and read median **+8.85%** with 11 rows past ±10%, nearly all of them POSITIVE
  and on paths 2.3.5 never touched (`interference_pattern` +16%,
  `coating_reflectance` +13.7%). That is the uniform-upward-shift signature of a
  contaminated sample, and it would have entered `bench-history.csv` as a baseline.
  Checking the load before benchmarking is now part of the routine.
  ⚠ `spectral/wavelength_to_rgb` reads **+19.05%** (42 → 50 ns) in the clean run
  and is **not** claimed as a regression: nothing in 2.3.5 touches
  `spectral_core.cyr`, and at 8 ns of movement on a sub-100 ns row it sits inside
  the 40% spread this host is documented to have. Listed so it is not mistaken for
  signal later.

- ⭐ **AND THE 2.3.4 NUMBER WAS THE OUTLIER, FOR A REASON WORTH WRITING DOWN.**
  2.3.4 measured this same lever at **−5.8%** on `spd_to_json` and I recorded the
  gap against an earlier −19.6% estimate as unexplained. The explanation is that
  **bayan's `_jb_append_string` appends string content ONE BYTE AT A TIME** —
  `str_builder_add_cstr_a` with a 2-byte buffer, i.e. a strlen, a grow-check and a
  memcpy call per character, for every key and every string value. Allocation
  count explains only ~11–25% of the time recovered; the rest is that loop.
  ⚠ So the win tracks **string content**, not object complexity: `spd_to_json` has
  3 short keys against 81 floats (−5.8%), `medium_to_json` has 10 string bytes
  (−34.3%), a 6-surface prescription emits 255 string bytes (−34.5%). Recorded in
  the roadmap so the next document's win can be predicted rather than guessed.

### Fixed

- ⛔ **`trace_surface(0, …)` SIGSEGVed — a null handle in the funnel the entire
  tracing stack runs through.** It read `TraceRay_pos(0)` before any validation;
  verified at exit **139** with a core dump. `trace_sequential`,
  `trace_sequential_polarized` and the recursive tracer all call it in a loop, so
  **one null surface in a caller-built list took the process down instead of
  reporting**. Now guarded, returning 0 with `PK_ERR_INVALID_PARAMETER` to match
  the aperture and geometry rejects beside it.
  ⚠ **2.0.2 swept seven public entry points for exactly this class and 2.2.8 found
  four more; `trace_surface` was missed by both.** `cyrius coverage` cannot see it
  — the function is at 100% reference coverage because every test calls it with
  valid handles. Found this release only because an investigation into an
  unrelated allocation question happened to poke it. Mutation-checked: deleting
  the guards restores the crash.

- ⛔ **The wire format of all seven serializers is now pinned to exact bytes.**
  Before 2.3.4 nothing pinned any of them; a round-trip test structurally cannot,
  because prakash's own decoder would accept a format only prakash emits. The
  format is a published contract that consumers and other languages parse.
  Byte-identity against faithful clones of the tree forms was verified across
  **20 fixtures** — ordinary values, `+inf` / `-inf` / NaN, negative zero, every
  JSON escape class, empty names, and empty / one / six-surface prescriptions,
  plus all five null sentinels — **0 mismatches**. That harness was a throwaway;
  the assertions in `tests/serialize.tcyr` are what guards the format from here.
- **Escaping now goes through the stdlib's `str_builder_add_json_str`**, verified
  byte-identical to bayan's `_jb_append_string` across **all 255 reachable byte
  values** (0 mismatches) before the swap. The two differ only in mechanism —
  `putc` against a per-character `add_cstr` — which is precisely the cost above.

### Added

- **`serialize/prescription_to_json` benchmark row** (21.4 µs) — the only other
  serializer with a loop and the second-heaviest, previously unmeasured.

### Changed

- **docs/development/roadmap.md** — the `trace_surface` row rewritten from
  measurement; see *Not implemented* below. Three constraints recorded:
  bayan's per-byte string cost and how to predict the win from string content;
  that `str_builder_add_json_str` is a safe drop-in; and that CLAUDE.md's
  "write into a caller buffer" rule carries an unstated precondition.

### Not implemented — designed, measured, and deliberately deferred

- ⚠ **`trace_surface`'s boxing.** Designed and measured this release but NOT
  changed, because it is a bite of its own and 2.3.5 already rewrote seven
  functions. Three corrections to what the roadmap claimed, all now recorded there:
  ⛔ **The fix it proposed is illegal.** "A caller-supplied flat buffer" aliases:
  `trace_sequential` retains every hit in a returned vec and
  `_trace_recursive_inner` leaks `best_hit`'s hit_point into long-lived
  `TraceSegment`s. Demonstrated — both entries of the returned vec became the same
  pointer and hit[0]'s data was destroyed. **CLAUDE.md's caller-buffer rule only
  holds when the caller owns the lifetime.**
  ⛔ **Its rationale was wrong: allocation volume does not move at all** — 128 B
  per call, 11,304 B per `spot_diagram`, identical either way. The change buys
  time, not the leak reduction the serialize work is about.
  ⛔ **Its projections were 1.6–1.8× optimistic**, taken from an unfaithful clone.
  Measured on the real functions: `trace_surface` plane **−25.7%**, sphere
  **−18.6%**, `trace_sequential` **−14.4%**, `spot_diagram` **−8.4%** — real, but
  not the −36% / −23% / −15% the row promised.

## [2.3.4] - 2026-09-15 — the disabled trace path was never free, and the serialize backlog was aimed at the wrong row

Two 2.3.x items, both of which turned out to rest on a false belief written in a
comment. Suite **6568 → 6576 assertions across 31 suites**, 0 failed.
`cyrius audit` exits 0.

### Performance

- ⭐ **`_prk_trace` cost 28–37 ns per traced entry with tracing OFF; now 7 ns and
  flat (−74% to −81%).** It called `sakshi_trace(name, strlen(name))`, and
  `strlen` is an **argument** — evaluated before the call, every time, to produce
  a length `_sk_log` immediately discarded because the runtime level (SK_INFO)
  already suppressed the message. The level test now comes first, so a suppressed
  trace never touches its label.

  ⚠ **The comment above it asserted the opposite and was wrong on both halves.**
  It said tracing was "near-free when disabled" because `sakshi_trace` is
  "compile-elidable (#if SAKSHI_LEVEL)". It is not elided here: sakshi's own
  `#ifndef SAKSHI_LEVEL` defaults it to **5**, and prakash never defines it, so
  the branch is live in every build. And even elided, the `strlen` argument would
  still have run. Both corrected in place.

  ⚠ The old cost **scaled with the label**: 28 ns for a 13-character marker,
  37 ns for a 34-character one. The new form is 7 ns for both. This is on all
  **32** `_prk_trace` sites, i.e. at the entry to most public optics operations.

  ⭐ **The suite corroborated the mechanism, not just the number.** On a quiet box
  against the 2.3.3 rows, median **+0.00%**, and the three largest movers are all
  traced operations, each moving by about its own label's `strlen` cost:
  `spectral/wavelength_to_rgb` **62 → 42 ns** (−32.3%, one site, 17-char label),
  `lens/seidel_coefficients` **90 → 62 ns** (−31.1%, one site, 19-char label), and
  `ray/trace_sequential` **634 → 559 ns** (−11.8%, its own entry plus
  `trace_surface`'s, once per surface). Untraced rows did not move. That the
  savings track label length AND trace-site count is what makes this the
  explanation rather than a coincidence.

### Added

- ⭐ **`serialize/spd_to_json` benchmarked for the first time: 71.748 µs — 25×
  `rgb_to_json`'s 2.861 µs.** ⛔ **The serialize backlog has been pointed at the
  wrong row for three releases.** Everything written about `serialize` — the 2×
  gap, the 85/14 split, the arena that 2.3.3 measured at −1.8% to −4.4% — was
  about `rgb_to_json`, which emits **3** floats. `spd_to_json` emits **81** and
  allocates *inside the loop*, and nothing had ever measured it.
  Roughly 68% of it is Grisu2 rendering (off-limits), leaving **~23 µs** of
  construction against the ~0.3 µs that the entire arena debate concerned. The
  roadmap row is rewritten around it.

- ⭐ **…and then rewritten off the value tree: `spd_to_json` 71.76 → 67.59 µs
  (−5.8%), allocation volume 6,808 → 2,576 bytes per call (−62%).** An Spd carries
  ~81 samples, so the tree form allocated a JSON float node AND a vec push **per
  sample** — 162 allocations — to build a structure the serializer consumed three
  lines later. It now emits straight into a `str_builder`.

  ⚠ **The memory number is the one that matters, not the time.** prakash's bump
  allocator never frees, so every `spd_to_json` call permanently consumed 6.8 KB;
  a consumer serializing a few thousand SPDs was giving up ~27 MB it could never
  reclaim. The −5.8% is real but modest precisely because Grisu2 dominates, and
  **Grisu2 is untouched** — the same `bayan_f64_to_json` the tree walker used.

  ⚠ Note the honest gap against expectations: 2.3.3 measured this lever at −19.6%
  on `rgb_to_json`. It is −5.8% here, because the float path is a far larger share
  of an 81-sample document than of a 3-float one. The rgb percentage did not carry,
  which is why it was re-measured rather than assumed.

### Fixed

- ⛔ **The Spd wire format was never pinned, and a round-trip test cannot pin it.**
  The only coverage was `spd_from_json(spd_to_json(x))` — which passes for ANY
  format change, as long as prakash's own decoder accepts whatever it now emits.
  The format is a published contract. Now pinned to exact bytes:
  `{"start_nm":380.0,"step_nm":5.0,"values":[0.1,2.0,0.3333333333333333,0.0]}`,
  plus the single-sample case (no trailing comma) and negatives. Mutation-checked:
  dropping the separator comma or renaming a key fails the named assertions.
- ⛔ **Negative zero does not survive the wire, and now says so.** bayan's Grisu2
  renders `-0.0` as `"0.0"`, so a round-trip turns −0.0 into +0.0. **Pre-existing
  upstream behaviour, not a 2.3.4 regression** — verified by a byte-for-byte A/B
  of the old tree path and the new builder path before the swap, which agree
  exactly here. Pinned as the one documented exception to an encoder described as
  bit-exact everywhere else. Not worked around: a signed zero in a spectral power
  distribution has no physical meaning, and the fix belongs upstream.
- **tests/serialize.tcyr guards the decoded handle before dereferencing it.**
  `spd_from_json` documents 0 as its failure return and four accessors read
  straight off it, so a decode regression took the whole suite down with SIGSEGV
  and the remaining assertions never ran. Found while mutation-testing the pins
  above: both mutants failed correctly *and then crashed*. They now report four
  named failures instead.

- **tests/hardening.tcyr** — the trace gate asserted in **both** directions, via
  sakshi's ring buffer: the event count must RISE at `SK_TRACE` and stay flat
  below it, for `_prk_trace` directly and for a real traced operation
  (`trace_surface`) end to end.
  ⚠ **Nothing in the tree could previously have caught a broken trace path.** The
  only coverage was three lines asserting that changing the level does not perturb
  a computation — which would not notice tracing having gone permanently dark. A
  one-directional test would not have been enough either: checking only the
  suppressed case passes on `return 0;` as the entire function body. Both mutants
  — predicate reversed, and body replaced by `return 0;` — die on exactly the two
  assertions that encode them.

## [2.3.3] - 2026-09-15 — the arena that measured out at 4%, and a zero-fill nobody could observe

Answers the question 2.3.2 left open — *is the `rgb_to_json` lever an upstream
bayan issue or an internal repair?* — and the answer turned out to be neither
worth doing. What replaced it is a −27% win on a different row. Suite
**6537 → 6568 assertions across 31 suites**, 0 failed. `cyrius audit` exits 0.

### Fixed

- ⛔ **RETRACTION: 2.3.2's roadmap note on `rgb_to_json` was wrong twice, and so
  was my correction to it.** The released note said bayan's `_a` allocator
  variants did not cover `bayan_json_v_obj_new` / `_float_new`. **They do** —
  bayan ships **15** `_a` variants covering every constructor that path uses, and
  has since the first vendoring. There was never an upstream issue to file.
  ⛔ The correction I then wrote claimed `alloc()` "takes a LOCK on every call".
  **It does not.** `_alloc_lock_acquire` early-returns while
  `_threads_active == 0`, and prakash never arms threads — `src/` contains no
  `thread_create`. There is no lock to remove. Both are corrected in the roadmap;
  the released 2.3.2 entry is left as written, with the correction recorded here
  rather than by rewriting history.

### Performance

- ⭐ **`wave/pattern2d_normalized_64x64` 15.32 → 11.13 µs (−27.4%)**, every one of
  4096 cells bit-identical. `pattern2d_new` zero-fills `width * height` cells, and
  its three internal callers overwrite every one of them before reading any. A
  private `_pattern2d_new_uninit` now serves those three; each call site carries a
  comment naming the loop that makes it safe. Confirmed in the suite proper:
  the benchmark row reads **11.696 µs** against 16.08 before.

  ⚠ **The public constructor keeps its fill.** `pattern2d_new` is API that soorat,
  kiran and ranga consume, and dropping the fill there would change what a
  consumer sees with no signal. The win costs the public path nothing because the
  internal callers no longer take it.

  ⚠ **Hoisting `f64_from(0)` out of the fill loop was tried first and is NOT the
  win** — measured *slower*, 6.26 µs against 6.02. `f64_from(0)` already costs
  nothing; the stores are the cost. Recorded in the source so it is not retried.

  ⭐ **The CSV suite then reproduced the A/B almost exactly, on a quiet box:**
  **16,081 → 11,675 ns, −27.40%** against the same-binary figure of −27.4%. Suite
  median **+0.00%**, mean −0.61%, and **1 of 36** rows past ±10% — that one row
  being the one that changed. Every other mover is ≤ 8.8% on a sub-100 ns or
  low-µs row, i.e. noise, and none is claimed.

### Changed

- ⛔ **The `rgb_to_json` arena is measured, rejected, and written down so it is not
  attempted again.** Two independent measurements agreed: construction is
  **10.9–11.1%** of the row, an arena captures ~28% of that, and the whole prize is
  **−1.8% to −4.4%** — at or below per-arm jitter. Even with construction FREE the
  ceiling is **−11%**. Going through an allocator *handle* (`alloc_via`, an
  indirect `fncall2`) measured **worse** than calling `alloc()` directly.
  ⛔ **And it breaks the lifetime contract — reproduced, not theorised.**
  `bayan_json_v_build_a` puts both the `Str` header and its byte buffer in the
  passed allocator, so `arena_reset` at the top of the next call hands back the
  identical pointers and a previously returned string silently becomes the new
  result. Silent corruption, no crash — and `tests/prakash.bcyr`'s row discards its
  result, so the benchmark cannot see it, while `tests/serialize.tcyr` already
  holds one `to_json` result across a later `to_json` call.
  ⭐ The lever that IS large was never costed: **skipping the bayan value tree** —
  a `str_builder` emitting the same bytes measured **−19.6%**, hand-assembly into
  a stack buffer **−28.4%**. Recorded in the roadmap as the shape a future attempt
  should take.
  ⭐ *"Do not fix the float path"* is now **proven** rather than asserted:
  `bayan_f64_to_json` is 671 ns against 66 ns for the 6-decimal `fmt_float_buf` it
  replaced, same binary. Three floats × ~605 ns IS the ~1.9× step, and that
  renderer is what makes f64 round-trips bit-exact.
- **src/spectral_cie.cyr** — the two raw `==` bit comparisons that gate the CIE
  fast path now say why they are raw. `cycc` warns *"comparison mixes f64 and
  integer operands"* on both, because a `#derive(accessors)` getter's return type
  is untracked; ⛔ **`cyrius lint` cannot see this class at all**, so it surfaces
  only under `cyrius check` and had gone unremarked. The comparison is the intended
  bit-exact one — anything but bit-identical must take the interpolating path — and
  the comment says not to "fix" it into `f64_eq`.

### Added

- **tests/wave_pattern.tcyr** — 31 assertions on `pattern2d_new`'s zero-fill.
  ⛔ **They cannot fail today, and the block says so.** Deleting the fill entirely
  leaves the suite green at 606/606 — mutation-verified, not assumed: `alloc()`
  carves from freshly `mmap`'d pages the kernel has already zeroed, and prakash's
  bump allocator never frees and so never returns dirty memory. A fresh pattern
  reads as zero whether or not anything writes the zeros. The assertions are kept
  as a **tripwire**, not a proof — they are the only statement in the tree that the
  fill is a contract rather than an accident of the allocator, and they begin
  failing the day that allocator reuses memory. Per CLAUDE.md, a test that only
  samples the points a bug survives is worse than none, so this one does not get to
  claim it guards the fill.
  ⚠ Stated plainly as a consequence: the fill in the public constructor is
  currently **dead work** on this allocator. It was kept because the alternative
  couples a public guarantee to an allocator implementation detail.

## [2.3.2] - 2026-09-15 — eighteen constants that were divisions, and the bundle nothing ever linked

Works the 2.3.x bucket: the AI-bundle coverage hole, and the *Inline expansion*
performance row. Suite **6498 → 6537 assertions across 31 suites** (two new), 0
failed. `cyrius audit` exits 0.

⭐ **Every performance number below is same-binary with interleaved arms and
bit-identical output**, pinned by assertions that recompute the original
expression. Nothing here changes a published optics value.

### Performance

- ⭐ **Eighteen constant helpers were running a division on every call.** Each
  module carries its own guard epsilon — `_atm_eps15`, `_trace_eps15`,
  `_fr_eps15`, `_cie_eps15`, … — because Cyrius globals are last-one-wins, and
  fifteen of them were written `f64_div(F64_ONE, f64_from(1000000000000000))`,
  evaluated **per call**, from guard tests inside hot paths (Fresnel, ray
  tracing, Zernike, the CIE tables, the Smith geometry terms). Three more in
  `pbr_core` did the same. All are now hex literals.

  ⚠ **The file already said to do this.** `_pbr_ln2`'s comment reads *"written as
  a literal so it costs nothing at a call site"* — and `_pbr_eps15` sat on the
  very next line running a division. `_pbr_frac_1_pi`, two lines below
  `_pbr_alpha_min`, was likewise already a literal. The convention existed and was
  simply not applied.

- ⭐ **`pbr/fresnel_schlick` 16.3 → 12 ns (−26%)**, **`pbr/distribution_ggx`
  22 → 17 ns (−23%)**, **`pbr/cook_torrance` 93 → 79.7 ns (−14%)**. Three reps
  per arm, interleaved, spread ~1 ns. Beyond the literals:
  - `pbr_fresnel_schlick` writes out its clamp and its x⁵ instead of calling
    `f64_clamp` and `_pbr_pow5`. Cyrius has no `#inline`, so each of those was a
    real call in the cheapest and most-called function in the PBR set — soorat
    evaluates it per light per pixel. Measured in stages: 16.3 ns → 15 ns with
    `_pbr_pow5` expanded → 12 ns with both.
  - `pbr_distribution_ggx` called `_pbr_alpha_min()` **twice** — once to test the
    floor, once to assign it. Now read once.
  - `pbr_cook_torrance` called `_pbr_r(1, 1000)` **twice per invocation**, each a
    division plus two int→f64 conversions. Now the `_pbr_min_dot()` literal, read
    once: that single change took the row from −8% to **−14%**.

  ⚠ **This is the roadmap's *Inline expansion* row, and its warning held.** The
  rows are 16–22 ns, inside this host's 40% sub-100 ns spread, so a whole-suite
  comparison could not have established any of it. Every figure here comes from
  old and new implementations compiled into ONE binary with the arms interleaved
  three times.

  ⭐ **The whole-suite CSV run then corroborated it independently, which it is not
  usually able to do.** Recorded on a quiet box against the 2.3.1 rows: suite
  median **+0.00%**, mean −1.99%, and the three targeted rows are the **three
  largest movers in all 36** — `distribution_ggx` −26.09% (23 → 17 ns),
  `fresnel_schlick` −25.00% (16 → 12), `cook_torrance` −16.48% (91 → 76). A median
  of exactly zero is what makes the rest of that table readable: the only rows
  moving are the ones that were changed. ⚠ The three *positive* rows
  (`wavelength_to_rgb` +11.48%, `ray/v_number` +12.50% at 8 → 9 ns, `spd_at`
  +6.67%) are **not** claimed as regressions — nothing on those paths changed, and
  at 8–61 ns they sit squarely in the noise band. They are listed so the next
  reader does not mistake them for signal.

### Added

- **tests/ai_bundle.tcyr** (12 assertions) — ⭐ **nothing had ever compiled
  `dist/prakash-ai.cyr` the way a consumer does.** CI regenerates the AI bundle
  and diffs it, which proves the bundler is deterministic, not that the result
  links; `tests/ai.tcyr` includes `src/ai.cyr`, the source. So an AI bundle that
  assembled but did not link — a module dropped from `[lib.ai]`, a symbol that
  resolves in `src/` but not in bundle order — would have passed every gate. The
  core bundle never had this hole, because `examples/*.cyr` include
  `dist/prakash.cyr` and CI runs them. This closes it symmetrically, asserting on
  both halves: the AI client's defaults and error channel, and optics values
  (`ray_snell`, `wavelength_to_rgb`, the FFT-backed `psf_diffraction_limited`)
  proving `[lib.ai]` really is `[lib]` + the client. Mutation-checked: pointed at
  the core bundle, all three AI symbols come back undefined and it fails to
  compile.
  ⚠ Until 2.3.1 the only thing that compiled this bundle was an untracked
  `_probe_ai_bundle.cyr` in the repo root. It asserted nothing, exited 0
  unconditionally, and CI never ran it.
- **tests/constants.tcyr** (21 assertions) — pins all eighteen literals by
  recomputing the original expression and comparing bit-for-bit, plus two rows
  asserting the 1e-15 and 1e-10 families agree across modules so a typo in one
  module's digits fails twice. Mutation-checked on a single flipped nibble.
  ⚠ **It includes `src/`, not `dist/`.** Including the bundle was the first
  attempt and is the wrong instrument: the bundle is a build artifact, so a
  constant edited in `src/` without a `cyrius distlib` would be checked against
  the old digits and pass — the exact edit these rows exist to catch. That the
  first version failed to compile against a stale bundle is what surfaced it.

### Changed

- **`#must_use` added to `_pbr_r`, `_pbr_eps15`, `_pbr_alpha_min` and
  `_pbr_frac_1_pi`** — all pure, all missing it, each having been packed directly
  beneath another function's doc block so the attribute above bound to its
  neighbour. Same shape as the 2.3.1 near-miss, found by reading the block rather
  than by any gate.
- **docs/development/roadmap.md** — bucketed by the **release class a change
  implies**: `2.3.x` (patch, no public API moves), `2.4.x` (minor, adds API),
  `2.x` (demand-gated subsystems), and Blocked. ⚠ The buckets are a SemVer
  classification, **not a queue** — anything within one can ship in any order or
  combination, so reshuffling is free by construction and nothing here depends on
  anything else here. Stated in the file so the property survives editing.
- **Repo root cleaned.** `_probe_ai_bundle.cyr`, `_probe_bundle_fft.cyr` and
  `_probe_pow.tcyr` deleted — all three landed in `15d900c` during the 2.2.9 bump,
  none asserted anything, and CI never ran any of them. `_probe_pow.tcyr` was
  fully superseded by `tests/hardening.tcyr`'s 251 live assertions; the two bundle
  probes are replaced by `tests/ai_bundle.tcyr` above, which actually asserts. The
  empty `_audit_probe/` directory is gone. The root now holds only the documented
  structure.
- **dist/** — both bundles regenerated at v2.3.2.

## [2.3.1] - 2026-09-15 — the docs gate that had never been green, and a three-release-old perf row whose premise was false

Closes the `cyrius audit` failure 2.3.0 documented, lands the top open performance
item, and rewrites the roadmap to be forward-facing. Suite **6438 → 6498
assertions across 29 suites**, 0 failed. `cyrius audit` exits **0** — verified by
its exit code, which is how 2.3.0 got this wrong.

### Fixed

- ⭐ **`cyrius audit` exits 0 for the first time since the docs stage began
  covering `tests/`.** 2.3.0 reported the failure without closing it: **33
  undocumented public fns**, 3 in `tests/ray_simulate.tcyr` and 30 in
  `tests/prakash.bcyr`. All 33 now carry a real one-line doc.

  ⚠ **Eight more were "documented" only by accident, and the gate could not tell.**
  `cyrius doc --check` accepts any `#` comment on the line above a declaration — so
  a section rule like `# ── Ray ────────` silently documented whichever benchmark
  happened to sit under it, while its neighbours counted as bare. Those eight now
  have descriptions of their own; the section rules stay as section rules.

  ⚠ **The sweep in `CLAUDE.md` is wider than audit's and was also failing.** Audit
  scopes `src tests`; the documented Work Loop runs `doc --check` over
  `examples/*.cyr` as well, where **21** further functions were undocumented. Fixed
  too, so both gates now agree. All four examples still compile, run, and format
  clean.

### Performance

- ⭐ **`atmosphere/sky_color_rgb`: 1,013 ns → 871 ns (−14%)**, bit-identical.
  The per-channel loop called `atm_sky_radiance_single_scatter` once per RGB
  channel, and that function re-evaluates `_prk_cos` plus **both** phase
  functions — Rayleigh, and Cornette-Shanks with its `f64_sqrt` and two divisions
  — none of which depends on wavelength. Three identical evaluations per call,
  every call. They are now computed once above the loop and passed into a new
  `_atm_sky_radiance_with_phase`; `atm_sky_radiance_single_scatter` keeps its
  signature and behaviour and is now a thin wrapper over the same core.

  ⚠ **The extraction silently stole the public function's `#must_use`, and the
  docs gate is what caught it.** Inserting the new helper directly above
  `atm_sky_radiance_single_scatter` placed it between that function and the
  `# doc` + `#must_use` pair written for it, so the attribute bound to the new
  private helper and the public function lost it — while the helper ended up
  carrying two. `cyrius lint` was clean either way; `cyrius audit` flagged it only
  as *1 undocumented public fn*, and the missing `#must_use` was visible only by
  reading the diff. This is the same defect hisab recorded in its own `vec2`/`vec3`
  helpers, where an inserted private function had held a public one's `#must_use`
  since 2.17.0. Both restored; count 416 → 417.

  **Measured same-binary, arms interleaved OLD/NEW three times** — the method
  `CLAUDE.md` requires and the only one this host supports at this magnitude:
  OLD 1.014 / 1.007 / 1.017 µs against NEW 867 / 871 / 876 ns. Within-arm spread
  is ~1% against a 14% separation, so the result does not depend on the 40%
  run-to-run spread that makes whole-suite deltas meaningless here.

  ⚠ **The roadmap row this closes had a false premise, and it had stood for three
  releases.** It read "the worst scalar row (19.7×) **and the only one that
  allocates**", filed under *Arena allocation*. `atm_sky_color_rgb` does not
  allocate — it writes into a caller-supplied `out` buffer — and
  `src/atmosphere.cyr` contains **zero `alloc(` sites**. An arena would have
  bought nothing.

  ⭐ **`atm_sunset_gradient`, forty lines below it, already did this hoist** —
  same three terms, lifted above its own loop. The defect was that one function
  disagreed with its immediate neighbour, which is the kind of thing a
  measured-impact row pointed at allocation will never surface.

### Added

- **tests/atmosphere.tcyr** — a 60-assertion bit-exactness sweep over the 4×5
  zenith/scattering grid the suite already uses. Each channel of
  `atm_sky_color_rgb` must equal `atm_sky_radiance_single_scatter` for that
  wavelength **bit-for-bit**, not to a tolerance: the claim being made is
  exactness, so a tolerance check would pass on an approximation and prove
  nothing. The unhoisted function is deliberately kept as the reference. Mutation
  -checked — swapping the two phase arguments fails all three channels with
  distinct bit patterns.

### Changed

- **docs/development/roadmap.md** — rewritten to be **forward-facing**; 219 → 142
  lines, **0** completed items, 17 open. The Completed release table, the met
  V2.0 exit criteria, the finished cross-crate bridges and three fully-`[x]`
  backlog sections are gone — that history is what `CHANGELOG.md` is for, and
  ~70 lines of closed items were burying the handful of things actually open.
  ⚠ What a finished item *leaves behind* is kept: the measurements that say an
  approach does not pay are folded into the open item they govern, under
  *Constraints established by measurement* — SIMD being exhausted, `hvec3_*`
  costing 2–11% internally, and the new rule to check a row's premise before
  optimizing against it. The file's header now states the policy so it does not
  silently refill.
- **CLAUDE.md** — the `roadmap.md` line in *Documentation Structure* described the
  old shape ("completed items, backlog, …"); it now states the forward-facing
  policy. `#must_use` count corrected 399 → **417** (measured, alongside a check
  that prakash uses **only** `#must_use` and `#derive` — no silently-ignored
  attributes, the hazard `CLAUDE.md` warns about since `cycc` accepts unknown ones).
- **src/atmosphere.cyr** — `_atm_sky_radiance_with_phase` extracted as described
  above; `atm_sky_color_rgb` hoists, with the wavelength-independence argument
  written down at the loop.
- **dist/** — both bundles regenerated at v2.3.1.

### Not attempted — checked rather than assumed

- **The `rgb_to_json` arena.** The roadmap's remaining lever is the 14% of that
  row spent on object construction, via bayan's `_a` allocator variants. Both
  (`bayan_json_v_obj_set_a`, `bayan_json_v_build_a`) do exist in the vendored
  bayan, so the swap looks mechanical — but prakash allocates through a **bump
  allocator that never frees**, so "pass an arena" is meaningless unless the arena
  is reused across calls, and `bayan_json_v_obj_new` / `_float_new` / `str_from`
  on the same path have no `_a` form to route through one. That is a question
  about allocator lifetime, not a find-and-replace, and it gets its own bite
  rather than riding along here. Recorded in the roadmap row.

## [2.3.0] - 2026-09-15 — hisab 3.x: the FFT grew an error channel, and discarding it still compiled

Toolchain **6.6.2 → 6.6.4**, hisab **2.11.2 → 3.1.1**, sakshi **2.4.11 → 2.5.2**, and the
vendored `lib/` re-synced to the 6.6.4 stdlib snapshot (which carries ganita **1.2.5**).
Suite **6420 → 6438 assertions across 29 suites**, 0 failed. Reference coverage holds at
**412/412 (100%)**. `cyrius fmt --check`, `lint`, `vet` and `deny` are clean and
`deps --verify` reads **111/111**.

⚠ **`cyrius audit` exits 1, and it did so before this release too.** Its `── docs ──` stage
reports **33 undocumented public fns** — 3 in `tests/ray_simulate.tcyr` (`biconvex_lens`,
`on_axis_ray`, `off_axis_ray`) and 30 in `tests/prakash.bcyr`, almost all of them one-line
`b_*` benchmark wrappers. Neither file is touched by this release, and the counts are
**identical with 2.3.0's changes stashed**, so this is inherited debt rather than a
regression. It is recorded here rather than quietly fixed because audit's scope is
`src tests` while the per-file `doc --check` sweep this project's process describes covers
`src/*.cyr` — which is why the gap sat unreported through several releases that claimed the
gate was green.

⚠ **hisab 3.0.0 IS A BREAKING RELEASE AND THE COMPILER NEVER SAID SO.** hisab replaced the
integer-error-code convention with the stdlib `Result<T, E>` across 48 functions, and
`num_fft` / `num_ifft` — prakash's entire hisab surface — are among them. They now answer
`Ok(0)` or `Err(HSB_ERR_INVALID_INPUT)`. prakash's four call sites all used the *discarding*
shape `num_fft(data, n);`, and **discarding a `Result` compiles clean**: the 2.11.2 → 3.1.1
bump built, linked and passed all 6420 existing assertions with the error channel silently
dropped on the floor. Nothing in the gate would have caught it. The migration was found by
reading hisab's changelog and grepping the call sites, not by a build error.

⭐ **prakash was spared the trap that shape usually springs.** hisab's own migration guide
records that a `Result` in *argument* position degrades silently to its tag — `Ok` = 0,
`Err` = 1, and `HSB_ERR_NONE` = 0 — so any `assert_eq(num_fft(...), HSB_ERR_NONE, ...)` would
have become `assert_eq(0, 0)` and kept passing while testing nothing. Grepped across `src/`,
`tests/` and `examples/`: prakash had **zero** hisab calls in argument position. The exposure
was the discarded return, not a vacuous assertion.

### Fixed

- ⭐ **`_pat_fft2d` discarded every FFT error and its doc comment claimed otherwise.** The
  function's header promised `PK_ERR_NONE` / `PK_ERR_ALLOCATION`, while both `num_fft` calls —
  the row pass and the column pass — threw their return away. Under 2.x that was a dropped
  integer code; under 3.x it is a dropped `Result`. Either way a rejected transform left a
  **half-transformed grid** that `_pat_fftshift_to_pattern` would then square into a
  plausible-looking intensity map, which is the exact "report, don't fabricate" failure this
  project's own rules name. Both passes now bind the `Result` and return
  `PK_ERR_INVALID_PARAMETER`; the tail returns the named `PK_ERR_NONE` rather than a bare `0`.

  ⚠ **The Err path is unreachable through the public API, which is why it had no test and
  nearly got none again.** `pattern2d_fraunhofer_*` and the PSF entry points size every
  dimension through `_pat_next_pow2`, so no public caller can hand `num_fft` a non-power-of-2
  `n`. The first repair was therefore **mutation-invisible**: deleting the new error check
  left the whole suite green at 572/572. The tests below call `_pat_fft2d` directly for that
  reason, and both mutants now die on exactly the assertion that encodes them —
  row check removed → *"rejects non-pow2 width"* fails; column check removed → *"rejects
  non-pow2 height"* fails.

### Added

- **tests/wave_pattern.tcyr** — 18 assertions (14 lines) covering the migration: `is_ok` on
  every success path at n = 1, 2, 4; the Err path at n = 3 pinning **both** the tag and the
  `HSB_ERR_INVALID_INPUT` code for `num_fft` and `num_ifft`; a bit-identity check that a
  rejected call leaves the caller's buffer untouched (num_ifft's header promises this — its
  conjugate pass would otherwise negate every imaginary part on the way out); and the three
  direct `_pat_fft2d` rows described above. The suite previously sampled only n = 1, 2 and 4,
  every one of which succeeds, so **it had no coverage of the rejection path at all**.

### Changed

- **cyrius.cyml** — `cyrius = "6.6.4"`, `[deps.hisab]` `tag = "3.1.1"`. The comment block
  above `[deps.hisab]` described hisab 2.11.2 / sakshi 2.4.11 / the 6.5.33 stdlib and is
  rewritten for 3.1.1, including the breaking-change note and why the compiler is not the
  migration tool here.
- **lib/** — re-vendored against the 6.6.4 snapshot. `cyrius deps` brought the 95 files of the
  declared `[deps] stdlib` contract; a `cyrius lib sync --full` then moved the remaining 15
  (niyama, yukti, patra, vani, mabda, sankoch, yantra, audit_walk, hashmap_fast, regression,
  sys, ws_server and three `unicode/` tables), which were tracked but stale — none is named in
  `[deps] stdlib` and none is referenced by any `src/` module. This clears the
  `./lib/ shadows version-pinned .../6.6.4/lib — 7 bundled lib(s) differ` warning at source
  rather than under `CYRIUS_NO_WARN_SHADOW_LIB`.
- **cyrius.lock** — 111 deps locked, 2 commit-pinned (hisab `50d2589` @ 3.1.1, sakshi
  `119698f` @ 2.5.2), and the lock now carries the trailing `cyrius	6.6.4` line 6.6.4 added
  as its guard against silently re-locking under an unchanged pin.
- **dist/** — both bundles regenerated at v2.3.0 (`prakash.cyr` 10106 lines, `prakash-ai.cyr`
  10346). The core bundle is still TLS-free under CI's own grep. The `.deps` sidecars were
  re-synced with `scripts/sync-deps-sidecar.sh` after `distlib`, as they must be: at 6.6.4
  `cyrius distlib` still infers the layout **backwards** for prakash's inverted two-bundle
  scheme, emitting 29 leaves for the math-only base (advertising the sandhi/TLS stack it never
  touches) against 25 for ai. The script restores the truth — **19 folds base, 28 ai**.

### Not exposed — checked rather than assumed

- **The ganita `f64_pow` zero-base pin still holds.** `src/error.cyr` keeps a deliberately
  redundant zero-base branch in `_prk_pow`, documented as a pin against a silent upstream
  revert. `tests/hardening.tcyr` cannot see through it — it asserts `_prk_pow`, whose own
  branch answers first — so ganita 1.2.5 was measured **directly** through a throwaway probe:
  `f64_pow(0, 2) = +0.0`, `f64_pow(0, 0) = 1.0`, `f64_pow(0, -2) = +inf`, bit-for-bit what
  1.1.4 gave. The probe was mutation-checked (a wrong expectation fails loudly) and deleted.
- **sakshi's tracing contract.** `sakshi_set_level` / `sakshi_trace` are unchanged across
  2.4.11 → 2.5.2; the vendored `lib/sakshi.cyr` byte-matches the 2.5.2 dep artifact, which is
  why `cyrius deps`' *"refusing to overwrite stdlib leaf 'sakshi'"* warning is benign — it
  reports a structural overlap (sakshi is both a declared stdlib fold and a transitive package),
  not a version conflict.
- **6.6.4's own repairs** — the 64 KB string-literal fix, `#deprecated` on tail calls,
  `public impl`, and the `public enum` visibility leak — touch no prakash source: prakash
  declares no `#deprecated` function, has no `impl` blocks, and (having no enums at all) cannot
  sit in the leaking position.

### Performance

**No change is claimed.** 36 rows recorded on a quiet box against the 2026-08-22 `772a033`
run: median **−0.99%**, mean −6.17%, **12 of 36** rows past ±10% **with mixed signs**
(`spectral/wavelength_to_rgb` −37.8%, `lens/mtf_diffraction_limited` +18.8%). That is not a
result — the movers are overwhelmingly sub-100 ns rows, the band where this host's documented
run-to-run spread reaches 40%, and the comparison crosses three weeks and a different commit.
The only source change on any measured path adds **one predictable-branch test per FFT row and
column**. Establishing a real delta would require both versions in one binary, which this
release does not do and therefore does not claim.

## [2.2.9] - 2026-09-11 — toolchain 6.5.33 → 6.6.2

⚠ **This entry was appended below the `0.1.0` notes at the foot of the file rather than at its
head, so the changelog's most recent release was invisible from the top for four commits.**
Moved into reverse-chronological order in 2.3.0; the text is unchanged.

### Changed

- **Toolchain `6.5.33` → `6.6.2`.** No source change; the value form needed none.
  Build, tests, and any bench/fuzz/distlib target the repo ships re-verified at the new pin.

## [2.2.8] - 2026-08-21 — A P(-1) review of the last three releases, which found that four of the fixes were wrong

Eight reviewers over the whole tree, then batched adversarial verification:
**18 findings confirmed, 0 refuted**. Suite **5775 → 6391 assertions across 29
suites**, 0 failed. Reference coverage reaches **412/412 (100%)** for the first
time. `cyrius audit` exits 0.

⚠ **FOUR OF THE DEFECTS WERE INTRODUCED BY 2.2.6 AND 2.2.7 — THE HARDENING
RELEASES.** The split-sum k, the Seidel q² term, the CRI reference CCT and the
scotopic tail were all either created or left half-done by the passes that
claimed to fix them, and in two cases the *tests written at the time pinned the
wrong value*. That is the same failure this project keeps finding in its own
history, committed while documenting it. Each is called out below with what the
original check could not see.

### Fixed

- ⭐ **The IBL Smith k was squared twice, and the split-sum broke energy
  conservation.** 2.2.7 wrote `a = roughness*roughness` — that IS alpha — and
  then `k = a*a/2`, giving `k = alpha²/2 = roughness⁴/2` where Karis' IBL remap
  is `k = alpha/2`. The split-sum scale A is the directional albedo of an F0 = 1
  material and cannot exceed 1; measured, `pbr_integrate_brdf_lut` returned
  **A + B = 1.304** at n·v = 0.1, roughness 0.6, and **A = 1.4547** at
  n·v = 0.05, roughness 0.5 — a surface reflecting 45% more light than reached
  it. With the correct k the maximum over a 210-point grid is exactly **1.000000**,
  at roughness 0 where it must be.

  ⚠ **The invariant 2.2.7 used to "settle" the k question cannot see this.**
  A + B = 1 at roughness 0 holds for *both* remaps, because both give k = 0
  there; the two also coincide at roughness 1 (k = 0.5). The error was a bulge
  over the interior, invisible at exactly the two points anyone would test — and
  the tests written for it in 2.2.8 pinned `smith_ibl(0.6,0.4,0.3) = 0.991285`,
  the implementation's own wrong output, with a second assertion labelled "pins
  k = alpha²/2 exactly" sitting at roughness 1 where nothing is discriminated.
  Both are replaced, and the LUT now asserts **A + B ≤ 1 over the whole grid**.
- ⭐ **Total internal reflection was treated as a miss, so the ray passed straight
  through.** `trace_surface` returned 0 for TIR exactly as for a geometric miss,
  and `trace_recursive`'s candidate filter is `prakash_is_err(e) == 0` — so a
  totally-internally-reflecting surface was **dropped from the nearest-surface
  search entirely**. Measured: a ray at 60° inside n = 1.5 (critical angle 41.8°)
  hitting a glass-air plane gave **interactions = 0** and a single
  EVENT_ESCAPED segment at full energy. The defining phenomenon of a prism or a
  light guide, silently deleted. TIR now returns a real `TraceHit` carrying the
  hit point and normal with reflectance = 1.0 and `ray_after` = 0, still
  reporting `PK_ERR_TIR`; the tracer reflects at full energy.
- ⭐ **Total internal reflection *inside* a layer produced NaN.**
  `_diff_cos_in_medium` returns 0.0 as its evanescent sentinel and
  `_diff_tmm_stack` consumed it as a real cosine: for s-polarisation eta = n·0 = 0
  and delta = 0, so `sin_d / eta` evaluated **0/0 = NaN** on the first iteration
  and NaN reached `r_s`, `t_s`, `r_avg` and `t_avg` with no error signal. For
  p-polarisation the eta guard dodged the NaN but delta = 0 collapsed the layer
  to the identity — the evanescent layer was **deleted from the stack**, which is
  why `r_p` was bit-identical for every thickness.

  Past the critical angle `cos = i·κ`, so delta and eta are both pure imaginary
  and the layer matrix stays `[[A, i·Bi], [i·Ci, A]]` with `A = cosh β`,
  `Bi = sinh β / η'`, `Ci = −η'·sinh β` — the existing real/imaginary split
  needed no restructuring. Frustrated-TIR tunnelling now works: glass → air gap
  → glass at 50°, R_s = **0.0055** at a 10 nm gap rising monotonically to
  **0.99999** at 1000 nm, with T decaying to 8e-6.
- ⭐ **The Seidel q² term was still wrong after 2.2.6, and 2.2.6's check was
  circular.** Three of the four bracket terms follow the stated "standard bracket
  ÷ n(n−1)" scheme; the q² term kept a factor of (n−1) too much. 2.2.6
  "verified" the argmin against `2(n+1)/(n+2)` — a value derived from the same
  bracket — so it agreed by construction. The independent result is the textbook
  best-form singlet, **argmin q = 2(n²−1)/(n+2) = 0.7143** at n = 1.5; the
  shipped code put it at 1.4286. Measured after the fix: 0.71 / 0.87 / 1.02 at
  n = 1.5 / 1.6 / 1.7 against 0.7143 / 0.8667 / 1.0162.
- ⭐ **Both coma coefficients were wrong**, sitting directly beside the bracket
  2.2.6 audited without looking at them. The Coddington coma bracket is
  `(n+1)/(n(n−1)) q + (2n+1)/n p`; the code had `2(n+1)` and `(3n+1)`. Coma
  crossed zero at **q = 0.55** where the true aplanatic singlet is **q = 0.80** —
  reporting zero coma for a shape with substantial real coma, and placing the
  coma-free shape on the wrong side of the spherical minimum, inverting the
  standard design conclusion. Now measured at exactly 0.8000.
- ⭐ **The CRI reference illuminant came straight from McCamy's cubic**, so a
  Planckian source did not score Ra = 100 — which it must, being its own
  reference below 5000 K. A 2000 K blackbody was assigned CCT 1981.4 K and scored
  **Ra = 99.1024**. The reference CCT is now refined by golden-section against
  the Planckian locus (22 steps over a ±3% bracket, ~0.002 K). Every blackbody
  from 2000–4800 K now scores **exactly 100.0000**, and Illuminant A — a 2856 K
  Planckian radiator — went from 99.9515 to **100.000000**. ⚠ The public
  `cct_from_xy` is deliberately still McCamy: it is the documented, tested
  approximation callers asked for.
- ⭐ **The scotopic V'(λ) tail 2.2.7 deliberately left alone was wrong in all 26
  entries.** 2.2.7 said it "could not be cross-checked to the same standard" —
  a claim about effort, not evidence; the CVRL/CIE 1951 table is public and
  machine-readable. The seam was detectable from the corrected head alone:
  successive-value ratios run ~0.671, 0.674 through the repaired region and then
  **collapsed to 0.369** at 650/655, in a curve that decays smoothly at ~0.68 per
  5 nm. The old tail also hit **exact zero above 710 nm**, which no luminous
  efficiency curve does. All 81 points are now bit-exact against CVRL.
- **The whole `Spd` consumer family dereferenced a null handle**, reachable
  straight from the untrusted-JSON decoder's documented failure return —
  verified end to end: a document with a scalar `values` field makes
  `spd_from_json` return 0, and `spd_to_xyz(0)` then killed the process. Guarded
  at the three dereference sites, covering all nine consumers.
- **`point_source_set` wrote 32 bytes past the end of the array and returned
  `PK_ERR_NONE`.** It checked `i < 0` and nothing else, because no length was
  recorded anywhere. An 8-byte length header now precedes the elements; element
  i is still at `arr + i*sizeof(PointSource)`, so no caller's layout assumption
  changed.
- **`multilayer_reflectance` / `multilayer_rt` segfaulted on a null layers
  buffer**; **`spectral_band_similarity` segfaulted on a null SPD** while its
  sibling `color_rendering_index` guarded it; **`pbr_integrate_brdf_lut` wrote
  NaN and reported `PK_ERR_NONE`** for `num_samples <= 0`, and wrote through a
  null `out` unconditionally. All now report.
- **`pbr_geometry_smith_ibl`, `pbr_geometry_schlick_ggx_ibl` and
  `ai_register_agent` had no test at all** — `cyrius coverage` reported them
  unreferenced. `ai_register_agent` still dereferenced a null client, which is
  precisely why it kept that through three hardening passes: it was the one
  public function nothing exercised. Coverage is now **412/412**.

### Changed

- **`cri_special`'s failure sentinels are split.** 0.0 is a *legitimate* R_i — a
  bad enough source scores 0, a very bad one scores negative — so returning 0.0
  on failure was indistinguishable from an answer. The documented null/index
  sentinels stay 0.0; internal failures now return NaN, which is never a valid
  R_i.
- **`docs/architecture/math.md` no longer claims to cover "all physics
  formulas"** — it omitted CIE 13.3, the transfer matrix, Zernike/Strehl,
  Malus/Jones/Mueller, two dispersion models, fibre optics and Huygens-Fresnel.
  The claim is narrowed and the omissions are listed. **README** and
  **overview.md** counts corrected, and README's Quick Start tag moved off 2.2.4.

### Performance

- ⭐ **`color_rendering_index` is 4.5× faster algorithmically: 202 µs → 44.5 µs**,
  and its heap per call drops **10.8×, 23.6 KB → 2,192 bytes**. Three causes,
  all introduced by 2.2.7: it recomputed the entire sample-independent half eight
  times (test XYZ, CCT, the whole reference SPD, both u,v / c,d pairs); it went
  through `spd_at` 81 times per sample — **16× per Ra call** — for values already
  at known offsets, which is the same defect the 2.2.6 review found in the
  photometry integrators; and `_cri_tcs_xyz` allocated a 648-byte scratch SPD per
  sample. The TCS integration is now fused, and **bit-identical** — preserving
  the `(power × tcs) × cmf` association, verified against the pinned Ra bits.
- ⚠ **And then CIE 13.3 conformance gave most of that back: 44.5 µs → 290 µs.**
  The reference-CCT refinement costs 22 Planckian locus evaluations. Net against
  2.2.7 the function is **~1.4× slower and correct** where it was faster and not;
  the benchmark row moves +130.7%. Golden-section rather than ternary halves the
  evaluations, and 16 steps instead of 22 would save ~66 µs at the cost of
  Ra = 99.9993 instead of exactly 100 — exactness was chosen.
- **No other performance claim.** Median across 36 benchmarks is −2.4% and no
  other row moves beyond this host's noise.

## [2.2.7] - 2026-08-21 — All seven deferred findings closed, including the two that needed the CIE datasets

2.2.6 recorded seven confirmed findings it would not fix. **All seven are closed
here**, plus a sixth defect found while investigating one of them. Suite
**5615 → 5775 assertions across 29 suites**, 0 failed. `cyrius audit` exits 0.

⚠ **THE LAST TWO ALMOST DIDN'T GET DONE, AND THE REASON WAS BAD PROCESS, NOT A
REAL CONSTRAINT.** They were first written up as "needs the CIE datasets, which
this repo does not have" — without checking the two places the data actually
was: the deleted Rust archive (which this very release mines for six other
findings) and the public CIE 15:2004 / 13.3 datasets. Both were reachable. The
lesson is recorded here because "I don't have the data" is a claim that has to be
tested before it is written down.

⚠ **THREE MORE INHERITED DEFECTS.** The transfer-matrix signs, the split-sum fit
and the split-sum integrator are all character-for-character identical in the
deleted Rust original (`git show 524a7aa^:rust-old/...`), bringing the running
total to **nine**. See the note in `CLAUDE.md`: the Rust archive is a fidelity
reference, not a correctness one.

⚠ **THE PATTERN IN THE TESTS IS NOW UNMISTAKABLE.** Every defect below was
guarded only by bounds checks. `multilayer_reflectance` had `R >= 0 && R <= 1`
against a value 4.75x wrong. `pbr_split_sum_scale_bias` had `bias >= 0 &&
bias <= 1` against a bias that was **identically zero at all 110 grid points**.
`_vlambda_scotopic` had "peak within ±10 nm" against a peak displaced by 7 nm.
A bound is not a value.

### Fixed

- ⭐ **The transfer-matrix layer product had two sign errors, making multilayer
  coatings up to 4.75x wrong.** With `M = [[m11, i·m12], [i·m21, m22]]` and a
  layer `L = [[cos δ, i sin δ/η], [i η sin δ, cos δ]]`, the product `M·L` gives
  `M12' = +m11 sin δ/η + m12 cos δ` and `M21' = m21 cos δ + m22 η sin δ`; both
  carried a negation (Rust `rust-old/src/wave/diffraction.rs:308-309`, identical).
  Fixed in `multilayer_reflectance` and `_diff_tmm_stack`.

  ⚠ **WHY EVERY TEST PASSED:** the two wrong signs flip `m12` and `m21`
  *together*, and the reflectance uses them only inside `num_i²/den_i²` — so a
  **single layer is bit-identical either way**, and at the design wavelength
  `cos δ = 0` kills the mixing term so quarter-wave stacks agree too. It needed
  2+ layers **and** an off-design wavelength. Verified against an independent
  complex-arithmetic TMM; all nine sampled points now match exactly:

  | | 1 layer | 2 layers | 3 layers |
  |---|---|---|---|
  | 450 nm | 0.016204 ✓ | 0.077175 → **0.130025** | 0.039460 → **0.187549** |
  | 550 nm (design) | 0.012601 ✓ | 0.085649 ✓ | 0.143126 ✓ |
  | 650 nm | 0.014368 ✓ | 0.080572 → **0.109545** | 0.066815 → **0.168553** |

- ⭐ **The split-sum bias term was identically zero, provably, and the scale ran
  backwards.** `pbr_split_sum_scale_bias` (Rust `pbr/advanced.rs:540,549`,
  identical) computed a bias polynomial `((0.042x − 0.1)x + 0.03)x − 0.002` that
  is **negative across the entire x = roughness² ∈ [0,1] domain**, multiplied it
  by a non-negative angular factor, and clamped to [0,1] — so it returned
  −0.000000 at every one of 110 grid points. Its scale factor
  `min(−1.613·ndv + 2.227, 1)` equals 1 for every `n·v` below 0.761 and then
  *decreases* to 0.614 at normal incidence: flat across most of the domain and
  lowest exactly where specular response is strongest. Replaced with the
  published Karis/Lazarov 2013 `EnvBRDFApprox`. Error against the (corrected)
  integrator over an 11×10 grid: scale max **0.9167 → 0.5547**, mean
  **0.3357 → 0.1275**; bias max **0.1456 → 0.0861**.
- ⭐ **And the integrator it approximates was wrong too — found while building the
  ground truth.** `pbr_integrate_brdf_lut` used the **direct-lighting** Smith
  remap `k = (r+1)²/8` where image-based lighting needs `k = α²/2`. Diagnosed by
  exact model match: a Python reference using the direct `k` reproduced the
  function's output **to six decimals at every sampled point**, and the IBL `k`
  did not. The invariant that settles it — at roughness 0 the split sum must
  satisfy **A + B = 1 exactly** for every angle, because F is the only thing
  being split — gave **0.2215** at `n·v = 0.1`; it now gives **1.000000** at
  every angle. New `pbr_geometry_smith_ibl` / `pbr_geometry_schlick_ggx_ibl` in
  `pbr_core`; the direct-lighting form is untouched for direct lighting.
- ⭐ **`_vlambda_scotopic` was not CIE 1951 V′(λ) — 30 of 81 entries corrected.**
  Its peak sat at **500 nm** where the CIE curve peaks at 507 (505 = 0.998,
  510 = 0.997 on this grid), and the 445–525 nm block was inflated by up to
  **+0.1174 at 475 nm** (0.8514 against 0.7340 — a 16% error on the steepest part
  of the curve).

  ⚠ **How the replacement was justified, since transcribing a table from memory
  is exactly the failure mode this repo keeps finding:** the shipped table
  already agreed with the CIE reference **exactly, bit-for-bit, at 25 of the 55
  points below 650 nm**, scattered across the range, disagreeing only across one
  contiguous band. A reference that reproduces 25 existing entries exactly is
  the same source, not a different one. Post-fix the table matches at all 55, is
  monotone rising to 505 and falling from 510, and peaks where CIE says.
  ⚠ **655–780 nm was deliberately NOT touched** — those 26 entries are all below
  2.5e-4 and could not be cross-checked to the same standard, so they were left
  alone rather than replaced on weaker evidence.
- ⭐ **`illuminant_f11` was not CIE F11, and `illuminant_f2` was off too — both
  replaced from CIE 15:2004.** F11's emission lines sat at 440/565/615 nm where
  the real ones are at 436/546/611. ⚠ **The port was not at fault**: the deleted
  Rust archive carries a byte-identical table
  (`git show 524a7aa^:rust-old/src/spectral/cie.rs`), so the error predates the
  translation. 75 of 81 F11 entries and 48 of 81 F2 entries corrected.

  | illuminant | before | after | published CIE |
  |---|---|---|---|
  | F2 | 0.37546, 0.37184 | 0.37207, 0.37512 | 0.37208, 0.37529 |
  | F11 | **0.46141, 0.46385** | 0.38054, 0.37691 | 0.38052, 0.37713 |
  | D65 | 0.31272, 0.32903 | unchanged | 0.31271, 0.32902 |
  | A | 0.44754, 0.40743 | unchanged | 0.44757, 0.40745 |

  ⚠ **Validated against two published quantities, neither fitted to.** Beyond
  chromaticity, the correlated colour temperature lands at **4007 K** for F11
  (nominal 4000) and **4230 K** for F2 (nominal 4230). And the transcription
  itself was verified **programmatically** — the installed hex bit patterns were
  parsed back out and diffed against the source dataset: **0 of 81 differ** on
  both tables. That mattered: three separate hand transcriptions of this data
  disagreed with each other, one of them silently dropping a repeated value to
  satisfy a requested count. D65 and A were already correct and are untouched,
  which is what isolated the fault to these two tables in the first place.
- ⭐ **`color_rendering_index` now computes real CIE 13.3 Ra.** It used to return
  an 8-band normalised-energy comparison that scored **F2 at 98.29 against a
  published Ra of 64** — a lamp famous for poor rendering reported as nearly
  perfect. ⚠ **Correct SPD data did not fix that**: with the CIE 15:2004 tables
  in place the old metric still says 97.20. The gap was never the data.
  The implementation is full CIE 13.3 — eight Test Colour Samples, CIE 1960 UCS,
  the von Kries `c`/`d` adaptation, CIE 1964 W\*U\*V\*, `R_i = 100 − 4.6·ΔE_i`,
  `Ra = mean(R1..R8)` — with a Planckian reference below 5000 K and a **D-series
  reconstruction from the S0/S1/S2 basis** above it. 891 new constants, all
  parsed programmatically from the CIE datasets rather than transcribed.

  | illuminant | CCT | prakash Ra | published Ra | reference branch |
  |---|---|---|---|---|
  | F2 | 4230 | **64.20** | 64 | Planckian |
  | F11 | 4007 | **82.85** | 83 | Planckian |
  | D65 | 6504 | **100.00** | 100 | D-series |
  | A | 2856 | **99.95** | 100 | Planckian |

  New `cri_special(spd, i)` exposes the per-sample R_i that Ra averages away.
  F2's **R8 = 33.3** reproduces the documented deep-red failure of cool-white
  fluorescent, against **R3 = 90.3** for yellow-green — a spread no single
  number shows. The old metric survives, honestly named, as
  `spectral_band_similarity`, and is pinned separately.
- **All six `*_to_json` encoders dereferenced a null handle.** The decode side was
  hardened in 2.0.2 and pinned; the encode side never was. Each now returns the
  same 0 sentinel the decoders use.

### Changed

- **`spectral_band_similarity` is the honest name for the old metric**, which is
  no longer pretending to be CRI. ⚠ **`color_rendering_index` keeps its name and
  changes its meaning** — it now returns real Ra, so callers get 64.20 for F2
  where they used to get 98.29. That is a behaviour change and it is deliberate:
  the name was always a promise the code did not keep.
- **`CLAUDE.md` is now a Cyrius document.** Every quality gate it named was a
  `cargo` command that cannot run in this repo. The P(-1) and Work Loop gates now
  read `cyrius fmt --check` / `lint` / `doc --check` / `vet` / `deny` /
  `deps --verify` / `audit`, with the caveat that `cyrius lint` **exits 0 even
  with warnings** so its stdout must be grepped. Also corrected: "Flat library
  crate" → the two-bundle `cyrius distlib` layout; "MSRV 1.89" → the cyrius 6.5.33
  pin; "Cargo.toml in sync" → `VERSION` via `${file:VERSION}`; a new step 12 for
  regenerating the bundles (⚠ `cyrius distlib` **overwrites** the `.deps`
  sidecars, so `sync-deps-sidecar.sh` must follow it every time).
  ⚠ **`#[inline]` and `#[non_exhaustive]` are retired, not translated** — Cyrius
  has neither, and **`cycc` silently ignores unknown attributes** (verified:
  `#definitely_not_a_real_attribute` compiles and lints clean, exactly as
  `#inline` did). The rule had **zero** instances across 8382 lines of `src/`
  because it was never followable. Real attributes, per the vendored stdlib:
  `#must_use`, `#pure`, `#derive`, `#naked`, `#io`, `#host_only`.
- **README** no longer advertises F2/F11 as usable standard illuminants, or the
  band-similarity metric as CRI.

### Notes

- **F2 and F11 now reproduce their published chromaticities** — see the *Fixed*
  entry above. The wrong-value pins written earlier in this release did exactly
  what they were for: all four failed the instant the corrected tables landed.
- **The 1458 hand-transcribed spectral constants finally have an external check.**
  `tests/spectral_cie.tcyr` had 1168 assertions and **not one pinned a table
  value against an outside reference** — they asserted non-negativity, [0,1]
  membership and three argmax positions, all of which a completely wrong table
  satisfies. Chromaticity round-trips now exercise 81 SPD values and 243 CMF
  values per assertion against a published answer, plus eight CMF landmarks.

### Performance

- ⚠ **`pbr_split_sum_scale_bias` is 24% slower: 85 ns → 105 ns**, measured
  same-binary, 2e6 iterations × 2 rounds. Karis' form needs `2^(-9.28·n·v)`,
  which costs a `_prk_exp` where the old polynomial cost none. It buys a bias
  term that is not identically zero.
- ⚠ **No other performance claim is made, and the whole-suite run is reported as
  NOT ATTRIBUTABLE.** Median +2.5% across 36 benchmarks — but `wave/zernike_poly`
  (+12.2%) and `atmosphere/rayleigh_cross_section` (+11.1%) moved as much as
  anything touched, neither is on a changed path, and the harness's measured
  timer floor itself moved 1342 → 1404 ns between runs. That is host drift.

## [2.2.6] - 2026-08-21 — A P(-1) review finds six wrong physics formulas, five of them inherited verbatim from the Rust original

`cyrius audit` **exits 0 for the first time**, and that was the small half of this
release. A nine-dimension P(-1) sweep produced 69 findings; the critical and high
ones were verified adversarially and by probe before any code moved. Suite
**5537 → 5615 assertions across 29 suites**, 0 failed.

⚠ **THE HEADLINE IS NOT "THE PORT HAS BUGS".** Five of the six numerical defects
below were recovered from the deleted Rust original at
`git show 524a7aa^:rust-old/...` and are **character-for-character identical**
there. The Cyrius port is faithful; the source was wrong. That makes 2.2.6 the
**first deliberate numerical divergence from the Rust reference**, and every site
carries the recovered Rust text and the measurement that condemns it. Bit-fidelity
to a wrong reference is not a virtue — but it is the project's stated anchor, so
the divergences are documented rather than quietly applied.

⚠ **EVERY ONE OF THESE PASSED A 5537-ASSERTION SUITE.** Where a test existed at
all it was sampling the points the bug happens to survive, wrapping the value in
`f64_abs`, or asserting a length and a name string. That pattern is called out
per finding, because it is the reusable lesson.

### Fixed

- ⭐ **GGX collapsed for smooth materials — a polished surface rendered DARKER
  than a rough one.** `pbr_distribution_ggx` used an ADDITIVE ABSOLUTE `1e-15` in
  the denominator (Rust `rust-old/src/pbr/mod.rs:59`, identical). At the specular
  peak the denominator is `pi*roughness^8`, which drops below `1e-15` at
  roughness ≈ 0.024 — from there the epsilon, not the physics, set the answer:

  | roughness | 2.2.5 | true `1/(pi*a^2)` |
  |---|---|---|
  | 1.0 | 0.318310 | 0.318310 |
  | 0.1 | 3183.098761 | 3183.098862 |
  | 0.01 | 7,609,427.7 | 31,830,988.6 (**4.2x low**) |
  | 0.001 | 999.999997 | 3.1831e11 (**8 orders low**) |

  The NDF stopped being monotonic in 1/roughness. The epsilon is gone; alpha is
  floored at 1e-8 instead (roughness 1e-4, below any physical material), which
  keeps a true GGX lobe and cannot divide by zero — `denom` is minimised at
  `n.h = 1` where it equals `a^2 >= 1e-16`.
- ⭐ **The Fresnel integrals were wrong in BOTH branches, by up to 15.5%.**
  Two independent errors, both inherited (`rust-old/src/wave/diffraction.rs`):
  - The x >= 1 auxiliary functions applied Abramowitz & Stegun 7.3.32/7.3.33 —
    whose coefficients are **linear in x** — to `x^2` and `x^4`, and then divided
    by a spurious extra `x` and `x^3`.
  - The small-x series used `1 - t^2/20 + t^4/1680` where the expansion of
    `C(x) = sum (-1)^n (pi/2)^2n x^(4n+1) / ((2n)!(4n+1))` gives
    `1 - t^2/10 + t^4/216`. The `/20` term is exactly **half** the correct `x^5`
    coefficient. S(x)'s `/42` and `/3960` are **3x** too large against `/14` and
    `/440`.

  | x | 2.2.5 C(x) | 2.2.6 | published |
  |---|---|---|---|
  | 0.5 | 0.496152 | 0.492344 | 0.492344 |
  | 0.9 | 0.828555 | 0.765222 | 0.764823 (**was +8.3%**) |
  | 1.5 | 0.466432 | 0.445620 | 0.445261 (**was +4.8%**) |
  | 3.0 | 0.511543 | 0.606989 | 0.605721 (**was -15.5%**) |
  | 5.0 | — | 0.563573 | 0.563631 |

  ⚠ **The suite sampled x = 0, 1 and 10 only** — 0 and 10 are fixed points of any
  approximation (0 and the 0.5 asymptote), and x = 1 sits exactly on the branch
  boundary where the two wrong forms agree to 0.08%. Reference values are Simpson
  quadrature on the defining integrals, cross-checked against published tables;
  16 new assertions pin both branches at 2e-3, A&S's stated bound.
- ⭐ **`trace_surface` intersected the whole SPHERE, not the optical surface.** It
  took the nearest positive root; the surface is only the cap containing the
  vertex. For a convex surface that is the near cap, so convex was always right —
  but a **concave surface reached from outside its own sphere took the back cap**,
  and because the normal is then flipped to face the ray, the transverse
  component came out with the opposite sign: **the concave surface refracted like
  a convex one**, with `err_out` left at `PK_ERR_NONE`. Measured, R = -50 at
  z = 0, axis-parallel ray at y = 10 from z = -200: hit `z = -98.99` with
  outgoing `dy = -0.067575`, against the correct vertex-cap hit `z = -1.010205`
  with `dy = +0.067575`.

  ⚠ **This suite's `ray_simulate` assertion count DROPPED BY 42, and that is the
  fix.** Its loops iterate over `TraceTree` segments, so a tree with phantom
  segments ran MORE assertions. A ray that had **already exited the lens** kept
  re-refracting through the non-existent back caps: the off-axis biconvex trace
  produced **17 segments / 8 interactions, recursing to depth 7**, where the
  physically correct tree is **8 / 3**. Energy summed to exactly 1.0 in both,
  which is precisely why the old assertions could not tell them apart. The tree
  SHAPE is now pinned.
- ⭐ **`prescription_doublet` shipped 34.7% off its requested focal length.** The
  cemented radius was `(n1-1)/(phi1/2)` — algebraically **identical** to `r1`, not
  its negative — so `R1 == R2` bitwise and the crown element had exactly zero
  power. Measured for f = 200, n1 = 1.517, v1 = 64, n2 = 1.648, v2 = 34:
  **EFL 130.53 → 200.01** (residual is the thick-lens term). `r4` needed the
  matching change: it was written as the standard
  `R4 = R3(n2-1)/((n2-1) - R3*phi2)` with `R3 = -r2` already substituted in, i.e.
  derived against the negated radius, so it only produced the right number while
  `r2` carried the wrong sign. ⚠ **The entire doublet coverage was
  `prescription_len == 3` and a name string** — no radius, no focal length.
- ⭐ **Third-order spherical aberration came out NEGATIVE — the wrong aberration
  direction.** `lens_seidel_coefficients`' bracket (Rust `rust-old/src/lens.rs:464`,
  identical) had only **three** terms and scaled the `p^2` one inconsistently, so
  the quadratic in q had a positive discriminant and crossed zero. A positive
  singlet in air is always undercorrected, so the sign is invariant. Minimum over
  q in [-4, 4] at p = -1, in bracket units:

  | n | 2.2.5 | 2.2.6 |
  |---|---|---|
  | 1.5 | **-7.353** | +3.813 (at q = 1.43) |
  | 1.6 | **-5.267** | +3.544 |
  | 1.7 | **-3.694** | +3.457 (at q = 1.46) |
  | 1.8 | **-2.440** | +3.444 |

  The bracket is now the standard Coddington form divided term-wise by `n(n-1)`
  to sit under the existing prefactor: the `p^2` term loses its extra `(n-1)` and
  the constant `n^2/(n-1)^2` — absent entirely — comes back. Cross-check: the
  corrected argmin `q = 2(n+1)/(n+2)` (1.4286 at n = 1.5, 1.4595 at n = 1.7)
  matches the standard form's argmin exactly. ⚠ **Every existing Seidel assertion
  wrapped the value in `f64_abs`**, which is exactly how a sign error survives.
- **`atm_air_mass` went negative past the horizon, turning transmittance into
  exponential GAIN.** The clamp was applied only to the degree value feeding the
  Kasten-Young correction term while `cos_z` used the RAW angle; past 90 deg the
  denominator goes negative. The angle is now clamped once, up front, and both
  terms use it, so air mass saturates at the horizon value. Measured:
  `air_mass(95 deg)` and `air_mass(180 deg)` are both 37.9196, and
  `atm_atmospheric_transmittance` at 95 deg is 0.3846 (was > 1).
- **`medium_from_json` minted a Medium with a negative refractive index and
  reported `PK_ERR_NONE`.** It called `_medium_mk` directly, bypassing the
  `n >= 1.0` invariant `medium_custom` enforces; it now routes through
  `medium_custom` and reports `PK_ERR_INVALID_INDEX`.
- **`interference_pattern` dereferenced a null `sources` pointer** — the one grid
  entry point the 2.0.2 null-guard sweep missed (`diffraction_pattern_2d` and
  `psf_from_wavefront` both guard theirs). Now returns 0, and rejects
  `num_sources < 1`.
- **A null Mueller matrix silently became a perfect absorber.** `mueller_get`
  returns 0.0 for a null handle, so `mueller_apply` produced the all-zero Stokes
  vector — indistinguishable from a computed total extinction. `mueller_apply`,
  `mueller_multiply` and `mueller_chain` now return the 0 sentinel, matching
  `mueller_set`, which already refused a null handle.
- **Plane-surface intersection accepted `t == 0`**, so a ray whose origin lies on
  the plane re-hit it at zero distance and `trace_recursive` re-entered the same
  surface. Now requires `t > _trace_eps10()`, matching the sphere branch.

### Changed

- **`main` and `mueller_set` are documented**, so `cyrius doc --check` is clean
  and **`cyrius audit` exits 0** — it had exited 1 on this repo before and after
  2.2.5. Comment-only: no code line moved.
- **`docs/architecture/overview.md` and `README.md` corrected** — both advertised
  5485 assertions, and overview.md also claimed 35 benchmarks against an actual 36.

### Performance

- ⚠ **`lens/seidel_coefficients` is 37% SLOWER, and that is the honest price of
  the sign fix.** Measured same-binary, 1e6 iterations, full struct-returning
  function on both sides: **75 ns → 103 ns**. The bracket is division-dominated
  and correctness needs one more division. Writing the new constant as
  `(n/(n-1))^2` rather than `n^2/(n-1)^2` recovered 4 ns of that (107 → 103) and
  is ~1 ULP more accurate (two roundings instead of three) — ⚠ the two forms are
  **not** bit-equal, differing in 13 of 30 samples over n = 1.0..4.0.
  Precomputing `1/(n(n-1))` once would recover more, and was **rejected**:
  reciprocal-multiply is not divide, and it would move every published Seidel
  value in a release whose job is correctness.
- **`pbr/distribution_ggx` is ~2 ns slower** (21 → 23 ns, same-binary, 3e6
  iterations, stable across rounds) — the alpha clamp replacing the additive
  epsilon. It buys 8 orders of magnitude of correctness.
- **Whole-suite median +0.0% across 36 benchmarks.** ⚠ Rows other than those two
  are not separately attributable: this host's run-to-run spread reaches 40% on
  the sub-100 ns benchmarks, which is why both claims above rest on same-binary
  A/B rather than the history CSV.

### Notes

- ⚠ **Seven confirmed findings are NOT fixed here** and are recorded rather than
  silently dropped. The three spectral-data ones each need an authoritative CIE
  source transcribed and re-verified, which is a research task, not a patch, and
  getting them wrong would be worse than leaving them documented:
  - `_illum_f11_data` is **not** CIE Illuminant F11 (wrong chromaticity, missing
    the mercury lines) though `illuminant_f11()` is public and advertised in
    README.md.
  - `_vlambda_scotopic` is **not** CIE 1951 V'(lambda) (peak displaced to 500 nm).
  - `color_rendering_index` returns ~85 for a monochromatic source and 98.3 for
    F2, whose published CIE Ra is 64. It is not CIE 13.3 and should either become
    it or be renamed.
  - `multilayer_reflectance`'s transfer-matrix product has two sign errors in the
    M12/M21 cross terms (2+ layers, away from the design wavelength).
  - `pbr_split_sum_scale_bias` has its `n_dot_v` dependence inverted; the bias
    polynomial needs refitting against `pbr_integrate_brdf_lut`, not patching.
  - The six `*_to_json` encoders have no null-handle guard — the mirror of the
    decode-side class 2.0.2 hardened (confirmed, downgraded to low: the
    documented contract is a valid handle).
  - **1458 hand-transcribed spectral constants are pinned by nothing but sign and
    range checks.** This is the systemic version of the three above.
- **`CLAUDE.md` still describes the pre-port Rust crate** — "Flat library crate",
  "MSRV 1.89", "SemVer 1.0.0", and cleanliness gates written as `cargo fmt` /
  `clippy` / `audit` / `deny` / `RUSTDOCFLAGS cargo doc`, none of which can run
  here. Left for the maintainer: it is the project's operating manual, and
  rewriting it is not a library change.
- One finding was **refuted** on verification: `ai_register_agent`'s missing null
  guard, correctly downgraded — the documented contract is a valid client.

## [2.2.5] - 2026-08-21 — `_prk_pow` conforms to IEEE-754 across the non-finite domain

2.2.4 documented one latent divergence in `_prk_pow` and deferred it as a
behaviour change. Sweeping the full C99 F.10.4.4 special-case table before
touching anything found **24 divergent rows, not one** — and the two that were
known were among the least severe. Suite **5485 → 5537 assertions across 29
suites** (+52, all pinning this table); **no existing assertion changed value**.

**Every row below was measured on both sides before it was written**: prakash on
cyrius 6.5.33 / ganita 1.1.4, and Rust as `(base as f64).powf(exp)` on rustc
1.97.1, both printed as raw f64 bits and diffed mechanically from a shared case
list. Agreement went **23/50 → 47/50** on that list, and 81/85 on the widened
one; the survivors are listed under *Notes* and are pinned to their wrong values.

### Fixed

- ⭐ **`_prk_pow` returned NaN for EVERY infinite exponent, and every infinite
  base.** Not in the 2.2.4 note — found by the sweep. Root cause traced, not
  guessed: `ganita_f64_pow` computes `exp(y * ln x)` and reaches `f64_exp` with
  an infinite argument, which is the x87 `exp` — NaN there. **That is the exact
  defect `_prk_exp` sits three functions above it to repair**, and pow inherited
  it through the delegate for as long as the shim has existed.

  | expression | 2.2.4 | Rust / 2.2.5 |
  |---|---|---|
  | `pow(1, ±inf)` | NaN | `0x3FF0…` (1.0) |
  | `pow(-1, ±inf)` | NaN | `0x3FF0…` (1.0) |
  | `pow(2, +inf)` / `pow(2, -inf)` | NaN | `+inf` / `+0` |
  | `pow(0.5, +inf)` / `pow(0.5, -inf)` | NaN | `+0` / `+inf` |
  | `pow(-2, +inf)` / `pow(-2, -inf)` | NaN | `+inf` / `+0` |
  | `pow(+inf, 2)` / `pow(+inf, -2)` | NaN | `+inf` / `+0` |
  | `pow(-inf, 3)` / `pow(-inf, -3)` | NaN | `-inf` / `-0.0` |
  | `pow(-inf, 2)` / `pow(-inf, -2)` | NaN | `+inf` / `+0` |

- ⚠ **One of those was REACHABLE from the public surface** — which is why this
  is a release and not another note. `br_absolute_magnitude_to_luminosity`
  computes `10^((4.83 - M)/2.5)`, so an infinite magnitude reaches `_prk_pow`
  with an infinite exponent: it returned **NaN**, and now returns `+inf` (and
  `+0` for the opposite sign). Measured against the verbatim 2.2.4 body in the
  same binary. ⚠ **The second candidate does NOT move and is not claimed to**:
  `atm_air_mass` also passes an infinite value to `_prk_pow`, but `_prk_cos(±inf)`
  is NaN by the trig guard, so the function still returns NaN overall — verified,
  and asserted as such rather than assumed. The other seven call sites pass a
  finite constant exponent and cannot reach any of this.
- **`_prk_pow(0.0, NaN)` returned 1.0** — the divergence 2.2.4 recorded. A NaN
  exponent is neither `> 0` nor `< 0`, so it fell through to the `F64_ONE` branch
  meant for `exp == 0`. Now NaN, per IEEE-754 / C99 (`pow(x, NaN)` is NaN for
  every base other than exactly 1).
- **`_prk_pow(1.0, NaN)` returned NaN** — the second case, confirmed empirically
  before it was touched: it delegated, and ganita computed
  `exp(NaN * ln(1)) = exp(NaN * 0) = NaN`. C99 says `pow(1, y)` is **1.0 for
  every y**, NaN and the infinities included. Now 1.0 exactly.
- **NaN sign and payload are now propagated, matching Rust.** Rust returns the
  operand's own NaN rather than canonicalising — measured:
  `pow(2, -NaN) = 0xFFF8…`, `pow(2, NaN:payload 7) = 0x7FF8000000000007`.
  `pow(-NaN, 2)` returned a **positive** NaN through 2.2.4 and now returns
  `0xFFF8…`. `pow(NaN, ±0)` remains 1.0 — `pow(x, 0)` outranks NaN propagation,
  which is why the C99 ordering is followed literally rather than rearranged.
- **A negative-zero base lost its sign.** `pow(-0, 3)` gave `+0.0` where Rust
  gives `0x8000000000000000`, and `pow(-0, -3)` gave `+inf` where Rust gives
  `-inf`. ⚠ **ganita's own comment justifies dropping this by asserting a
  negative zero is unreachable "through the f64 helper surface" because
  `f64_neg(f64_from(0))` yields +0. That is measured and it is wrong**:
  `f64_mul(f64_from(-1), f64_from(0))` yields `0x8000000000000000`. The
  constructor is asserted in `tests/hardening.tcyr` alongside the rows, so the
  claim cannot rot again.

### Changed

- **`_prk_pow` now implements the C99 F.10.4.4 order explicitly** — `pow(x, ±0)`,
  then `pow(1, y)`, then NaN propagation, then infinite exponent, infinite base,
  zero base, and only then the delegate. The cases overlap, and the order is what
  disambiguates them. A new private `_prk_is_odd_int` carries the parity test
  that decides whether a negative base or a negative zero keeps its sign;
  prakash owns it rather than calling ganita's private `_f64_int_is_odd`.
- **`tests/hardening.tcyr` pins the whole table, not the corner that was
  noticed.** Three assertions had been covering a 50-row domain, which is
  precisely how 24 rows stayed wrong with a green suite. +52 assertions,
  grouped as NaN exponent / infinite exponent / infinite base / negative zero /
  known-unfixed / reachable call site.

### Performance

- **No change, and this was measured rather than assumed.** The guard adds ~6
  integer compares ahead of a delegate that costs ~80 ns, so it should be
  invisible — and is. A/B of the new `_prk_pow` against the verbatim 2.2.4 body
  **in the same binary and the same run** (2,000,000 iterations × 3 rounds,
  base 0.7, exponent 2.4):

  | round | 2.2.4 body | 2.2.5 | |
  |---|---|---|---|
  | 1 | 82 ns | 82 ns | |
  | 2 | 83 ns | 81 ns | |
  | 3 | 82 ns | 81 ns | |

  ⚠ **The whole-suite A/B is NOT the evidence and is reported as inconclusive.**
  Across 8 interleaved runs per side it put `spectral/wavelength_to_rgb` at
  +15.9% — but also `spectral/planck_radiance` at **−39%** and
  `pbr/henyey_greenstein` at **−81%**, neither of which calls `_prk_pow` at all.
  This host's run-to-run spread exceeds the effect being looked for, so the
  same-binary measurement above is what the claim rests on.

### Notes

- **Three divergences are deliberately NOT closed, and are pinned to their
  measured-wrong values** so a toolchain bump cannot move them unobserved —
  the exact failure mode 2.2.4 documented. They are ULP inexactness in the
  `exp`/`ln` pair, not domain errors; closing them means a correctly-rounded
  pow, not a guard.

  | expression | prakash | Rust |
  |---|---|---|
  | `pow(2, 3)` | `0x401FFFFFFFFFFFFE` | `0x4020000000000000` (exactly 8) |
  | `pow(-2, 3)` | `0xC01FFFFFFFFFFFFE` | `0xC020000000000000` (exactly −8) |
  | `pow(2, 0.5)` | `0x3FF6A09E667F3BCC` | `0x3FF6A09E667F3BCD` (1 ULP) |

- **A fourth is left open, found by widening the sweep rather than reported.**
  `pow(-5e-324, 3)` gives `+0.0` where Rust gives `-0.0`. Traced: the magnitude
  comes from `exp(3*ln(5e-324))`, which **underflows to +0** (measured), and
  ganita then applies the sign with `f64_neg` — and cyrius's `f64_neg(+0.0)`
  yields `+0.0`, not `-0.0` (measured). The sign is lost in the delegate's
  underflow tail, not in the new guard, so repairing it means entering the
  inexact negative-base path this release leaves alone. A negative base:
  no prakash call site passes one.
- **The docs gate still reports 2 undocumented public fns** — `main` in
  `src/main.cyr` and `mueller_set` in `src/wave_polarization.cyr`. ⚠ Both are
  **pre-existing and outside this release's diff**, which touches only
  `src/error.cyr` and `tests/hardening.tcyr`; `cyrius audit` exits 1 on this
  repo before and after. Recorded rather than folded in silently.

## [2.2.4] - 2026-08-21 — Toolchain bump: fifteen cyrius releases, and a CI block that could not survive them

Cyrius **6.5.20 → 6.5.33**, hisab **2.11.1 → 2.11.2**, sakshi **2.4.10 → 2.4.11**,
and — vendored with the toolchain — sandhi **1.9.9 → 1.9.10** and ganita
**1.0.4 → 1.1.4**. No feature work.

Suite **5485 assertions across 29 suites, unchanged on both sides of the bump**,
and that is the point: **not one finding here was surfaced by a failing test.**
Every one is a claim that was measured once, written down, and then quietly
stopped being true — the same shape hisab recorded in its own 2.11.2, which
absorbed this identical toolchain range.

### Security

- **CI installed an unverified binary toolchain, and the step could not fail.**
  Both workflows fetched the release tarball with a bare `curl -sLO`, untarred
  it, and ended every copy in `2>/dev/null || true`. This repo ships a
  `SECURITY.md` and a security job while doing that — on the **release**
  workflow too, which builds the artifact that ships. Both now pipe the pin into
  the **upstream installer**, fetched from the pin's own immutable tag, which
  fails closed on a missing, unverifiable or mismatched `.sha256` (CVE-21) and
  verifies an **Ed25519 signature** over `SHA256SUMS` where one is published
  (CVE-13).
- **sandhi 1.9.10** (vendored) fixes a P1 in which `_sandhi_resp_frame_a`
  returned `SANDHI_OK` carrying a **NULL body pointer** when the allocator could
  not fit the body copy, so a caller that correctly checked
  `sandhi_http_err_kind(r) == SANDHI_OK` then read from address 0.
  ⚠ **prakash is on that code path** — traced, not assumed:
  `sandhi_http_post_opts` (used at `src/ai.cyr:209`) delegates to
  `sandhi_http_post_opts_a(default_alloc(), ...)`, so the arena-flavoured
  framing runs, backed by the **global** allocator. And `src/ai.cyr:211` does
  exactly what the bug defeated — checks `err_kind` and then trusts the body
  pointer. What prakash was **not** in is the regime that made it reachable in
  practice upstream: a *constrained* arena where `rbuf`'s eager allocation at
  the full `max_response_bytes` cap starves the body copy. prakash takes the
  global allocator and sandhi's default 262,144-byte cap, so reaching it needs a
  genuine global allocation failure. 2.2.3 shipped `lib/sandhi.cyr` at 1.9.9,
  **without** the guard; 2.2.4 ships it with.

### Fixed

- **CI could not have installed 6.5.33 at all — reproduced, `rc=1`.** The
  hand-rolled block laid the toolchain out **flat** as `~/.cyrius/{bin,lib}`,
  but cyrius resolves its stdlib snapshot from `~/.cyrius/versions/<pin>/lib`,
  so `cyrius deps` fails with *"pins version 6.5.33 but it is not installed
  at .../versions/6.5.33/lib"*. A new **`Verify toolchain matches the pin`**
  step now asserts this where it is diagnosable — the original failure surfaced
  two steps downstream as a path error.
- ⭐ **CI's own remediation advice would have truncated a contributor's source
  file to zero bytes.** On format drift the workflow printed
  `run 'cyrius fmt $f > tmp && mv tmp $f'`. `cyrius fmt` **rewrites in place as
  of cyrius 6.5.28** (it was stdout-only before), so that redirect captures
  **0 bytes** — measured — and moves an empty file over the source. The advice
  now reads `cyrius fmt $f`, and `CONTRIBUTING.md` carries the same warning.
  The instruction had been wrong since 6.5.28 and nothing executes it in CI, so
  only a human following it would have found out.
- **`fmt_float_buf` dropped the carry when a fraction rounded up to a full
  unit — and corrupted the fraction while doing it.** Measured either side, same
  source:

  | value | decimals | 6.5.20 | 6.5.33 |
  |---|---|---|---|
  | `wien_peak(5778)` = 501.5182 nm | 0 | **501.1** | 502.0 |
  | 2.96 | 1 | **2.10** | 3.0 |
  | 0.999 | 2 | **0.100** | 1.00 |
  | 9.99 | 1 | **9.10** | 10.0 |

  ⚠ **Blast radius is `examples/` only, and that is verified, not asserted:**
  `fmt_float_buf` appears in all four examples and in **no** file under `src/`
  or `tests/`. The library surface renders floats through bayan's Grisu2, whose
  6.5.20 → 6.5.33 diff has no hunk in the encoder — **no JSON byte moves**.
  `examples/basic_optics.cyr` now prints `Sun peaks at 502.0nm` where it printed
  `501.1nm`; the true value is 501.5182 nm, so the new output is the correct
  round and the old one was simply wrong.
- **The three `bayan.cyr` "assigning non-pointer to typed pointer" warnings are
  gone** — every prakash compile emitted them; the build is now warning-clean
  apart from the pre-existing `large static data` notes.

### Changed

- **`lib/` re-vendored from the 6.5.33 snapshot** — 30 files changed and
  **`async_macos.cyr` added** (new upstream; a partial refresh would have left
  `async.cyr` with a dangling include). Verified **byte-identical to
  `~/.cyrius/versions/6.5.33/lib`, file by file**, rather than assumed.
  ⚠ prakash's `lib/` was checked against **its own declared pin first** and had
  **zero drift** — hisab found its tree had arrived mid-sync and that comparing
  old-pin against new-pin would have shown a tidy diff and missed it. prakash
  was clean; the check is recorded so the next bump repeats it.
- **`ganita_f64_pow`'s domain moved, and `src/error.cyr`'s measured table was
  stamped "Measured on cyrius 6.5.20" with a row that had gone false.** ganita
  1.1.4 special-cases zero base, zero exponent and **negative base with an
  integral exponent** ahead of the `exp(n*ln(base))` path. Re-measured on this
  host, raw f64 bits:

  | expression | 6.5.20 | 6.5.33 |
  |---|---|---|
  | `pow(0, 2)` | NaN | `0x0` (0.0) |
  | `pow(0, 0)` | NaN | `0x3FF0000000000000` (1.0) |
  | `pow(0, -1)` | NaN | `0x7FF0000000000000` (+inf) |
  | `pow(-2, 3)` | NaN | `0xC01FFFFFFFFFFFFE` (−7.99999999999999982) |
  | `pow(2, 3)` | `0x401FFFFFFFFFFFFE` | `0x401FFFFFFFFFFFFE` *(control)* |
  | `pow(-2, 0.5)` | NaN | NaN *(control)* |
  | `pow(1, 0)` | 1.0 | 1.0 *(control)* |

  **Three controls hold on both sides**, so the flips are real and not an
  artefact of the probe. **Nothing prakash computes moved**: `_prk_pow` already
  produced those three zero-base values, which is precisely why 5485 assertions
  passed either side and the prose could rot unobserved.
  - **`_prk_pow` is KEPT, and its rationale rewritten** — the stdlib now
    produces the same bits, so the branch is a deliberate pin against a silent
    upstream revert, not a repair.
  - ⚠ **A negative base no longer fails loudly.** With an integral exponent it
    is now finite but inexact (`pow(-2,3)` vs Rust's exact `-8`), where it used
    to be a NaN somebody would notice. No prakash call site passes a negative
    base — verified across all nine `_prk_pow` / `ganita_f64_pow` sites — but a
    future one would now break bit-fidelity silently.
  - The same stale reasoning in `tests/hardening.tcyr` is corrected; its
    `(was NaN)` assertion messages are kept as history, now meaning *"before
    6.5.33"* rather than *"without the shim"*.
- **52 of 61 gated files reformatted.** ⚠ **This drift is PRE-EXISTING and is
  not caused by the bump** — measured with each toolchain's own wrapper against
  a pristine checkout: 6.5.20 flags **the same 52 files**, and `diff` of the two
  sorted lists is empty. CI's Format check was already failing. Proven
  **leading-whitespace-only**: 555 insertions against 555 deletions,
  `git diff -w` **empty**, and no file changed line count.
- **`bench-history.csv` gains derived `regime` and `floor_ns` columns, and the
  trend table now filters on them.** `scripts/bench-history.sh`'s header claimed
  the harness's per-call overhead "is included ... the min in the raw output is
  the better absolute proxy" — false since cyrius 6.5.19, which taught the
  harness to calibrate one clock read and subtract it. The script had been
  echoing the harness's own `[timer floor ...]` banner while its header denied
  it. `benchmarks.md` was consequently anchoring every Δ to a pre-floor
  baseline and printing artefacts like −98.3% as improvements.
  ⚠ **`regime` is DERIVED** — read from whether the harness printed that banner
  — so it cannot go stale the way the constant it replaces did. ⚠ **What it
  cannot do:** it separates "floor subtracted" from "floor not subtracted"; a
  future instrument change that kept printing the banner would not flip it.
  This run reports the **81 rows across 3 earlier runs** it excluded rather than
  quietly dropping them.
- **Stale version prose corrected** where it had become false rather than
  historical: `cyrius.cyml`'s `[deps.hisab]` block (which named 2.11.1, sakshi
  2.4.10 and "the 6.5.20 stdlib" in one sentence), `README.md`'s consumer
  snippet (which pinned cyrius 6.5.20 and **prakash 2.0.1, four releases
  behind**), `docs/architecture/overview.md`, and `tests/serialize.tcyr`'s
  header (which justified its ~1e-5 tolerance with "bayan renders floats to 6
  decimals" — untrue since bayan 1.2.1 replaced that renderer with round-trip-
  correct Grisu2; the tolerance is now loose, not forced).
  Historical narrative — prior CHANGELOG entries, the roadmap's per-release
  rows, `docs/benchmarks-rust-v-cyrius.md`'s 2.0.1-era numbers — was
  **deliberately left alone**: a figure stamped "as of X" is a record, not a
  claim. Where such a doc carried a *toolchain* claim that is now false
  ("Cyrius emits scalar f64 only — no SIMD"), a correction was added beside it
  rather than the record being rewritten.
- **The `.deps` sidecar behaviour was re-measured, and half of what prakash
  documented had changed.** The core bundle's **over**-reporting reproduces
  unchanged at 6.5.33. The ai bundle's **under**-reporting does not: through
  6.5.20 the pruned inference yielded literally `syscalls io`, and it now yields
  ten folds — still short of the stack sandhi needs, but a different shortfall.
  `scripts/sync-deps-sidecar.sh` and `overview.md` both corrected.

### Performance

- ⭐ **Binary 12,767,544 → 2,785,712 bytes (−78%)** and static data
  **10,792,936 → 798,472 bytes (−93%)**, from upstream restructuring of the
  large stdlib folds. Same source, same build command.
- ⚠ **No optics performance claim is made in 2.2.4.** 36 benchmarks compared
  against a pre-bump baseline captured on this host in the same regime: **median
  +0.9%**, and the single row moving ≥10% is `ray/fiber_na` at 9 ns → 8 ns —
  one nanosecond of quantisation at the harness resolution limit, not a signal.

### Notes

- **A known latent divergence is now documented rather than fixed.**
  `_prk_pow(0.0, NaN)` returns 1.0 (a NaN exponent is neither `> 0` nor `< 0`,
  so it falls through to the `F64_ONE` branch); the raw builtin returns 0.0;
  IEEE-754 / C99 `pow`, which Rust follows, says NaN. All three disagree. It is
  **pre-existing, not introduced here**, and unreachable from prakash today —
  every call site passes an exponent it computed itself. Fixing it is a
  behaviour change and belongs in its own release, not in a toolchain bump.
- `cyrius distlib --check` reports `dist/prakash-ai.cyr` STALE for prakash and
  always will: it regenerates the sidecar (10 folds) and compares against the
  28-fold override prakash deliberately owns. Bundle **content** is idempotent —
  verified by hashing across two consecutive generations. CI does not use
  `--check`; it regenerates, syncs, and diffs, which is correct.

## [2.2.3] - 2026-08-12 — Remove the `rust-old/` translation archive

The Rust original is out of tree. It was retained through 2.2.2 as the
translation reference; the 2.2.1 port-completeness review confirmed nothing was
left behind (all 282 `pub fn`, 37 structs, 5 enums accounted for; the 4 dropped
examples ported), so the gate it was waiting on is satisfied.

No code, test, benchmark or API change — the suite is **5485 assertions across 29
suites**, unchanged, and `rust-old/` was never a build input (no reference in
`cyrius.cyml`, CI or `scripts/`).

### Removed
- **`rust-old/`** — 42 files, 820 KB.

  **It is not lost.** Recover the archive as it stood with
  `git checkout 2.2.2 -- rust-old/`, or take the pre-port project from tag
  `1.2.0`, where the same 33 `.rs` files sit at the repo root. Individual files:
  `git show 2.2.2:rust-old/src/lens.rs`, `git show 1.2.0:src/lens.rs`.

### Changed
- **Four claims that would have become false are corrected**, rather than left to
  rot: `README.md` and `docs/architecture/overview.md` both said the Rust source
  was "retained in-tree"; `CONTRIBUTING.md` told contributors to "compare against
  `rust-old/`" when in doubt about bit-fidelity; and
  `docs/benchmarks-rust-v-cyrius.md` carried a markdown link to
  `../rust-old/benchmarks.md` that would have 404'd. Each now names the git
  incantation that retrieves what it refers to.
- **`docs/benchmarks-rust-v-cyrius.md` is marked as the 2.0.1-era snapshot it is.**
  It is kept because it is the only like-for-like Rust comparison and the Rust
  side can never be re-run now — but the Cyrius side has moved (36 benchmarks
  since 2.2.0; 2.1.1's allocation removals shifted rows such as
  `fresnel_integral_c`, 157 → 136 ns). Current numbers live in `benchmarks.md`.
- `.gitignore` drops the now-dead `rust-old/target/` and `rust-old/Cargo.lock`
  entries.

### Notes
- The per-file provenance comments across `src/` and `tests/` ("ported from
  `rust-old/src/ray/mod.rs`") are deliberately **kept**. They record where each
  module came from, which is still true and still useful; the paths resolve
  against tag 2.2.2.
- Bit-fidelity to the Rust original remains a stated property of the port. What
  changes is where the reference lives, not whether it exists — and the
  assertions that encode it (exact-ratio and hex constants, `powi`
  square-and-multiply, left-associative fold order) are all in the suite.

## [2.2.2] - 2026-08-12 — P(-1) audit: the crash every dimension found

A full audit/hardening/security sweep of the 2.2.1 tree across six dimensions,
every candidate handed to an independent skeptic instructed to refute it.
**14 findings confirmed, 4 refuted.**

Suite **5467 → 5485** assertions.

### Security
- **`pattern2d_max_intensity` SIGSEGVs on a null pattern — found independently by
  ALL SIX audit dimensions and reproduced as exit 139.** It was the only
  `Pattern2D` entry point without a null guard: `pattern2d_get`, `pattern2d_set`
  and `pattern2d_normalized` all got one in 2.0.2 and this one was missed. Null
  is not hypothetical here — it is the documented return of `pattern2d_new`,
  `diffraction_pattern_2d`, `diffraction_pattern_circular`, `psf_from_wavefront`,
  `psf_diffraction_limited` and `interference_pattern`, and `tests/hardening.tcyr`
  already asserted those return 0. So the suite pinned the null and then the next
  natural call killed the process. Now returns 0.0, which is the fold's own
  identity.
- **`_zern_single` stored through an unchecked `alloc`** — the one allocation site
  both the 2.0.2 and 2.1.1 sweeps missed. It backs every named aberration
  (`zernike_defocus`, `zernike_spherical`, `zernike_coma_x/y`, `zernike_astigmatism_*`).

### Fixed
- **Allocation failures that returned 0 without reporting it.** Four `err_out`-
  carrying functions returned the failure sentinel while leaving `err_out` at
  `PK_ERR_NONE`, so a caller following the documented `if (prakash_is_err(e))`
  pattern proceeded to dereference null: `trace_surface` (whose own in-library
  callers then deref it), `find_system_properties`, and the five
  `*_from_json` decoders on their terminal constructor. All now write
  `PK_ERR_ALLOCATION`.
- **`prescription_from_json` silently truncated a lens.** It discarded
  `prescription_add_surface`'s result, so a failed surface append produced a
  Prescription with **fewer surfaces than the document** and `PK_ERR_NONE` — a
  different lens, reported as success.
- **`rgb_to_u8` returned `INT64_MIN` for a NaN channel** where Rust's `as u8` is a
  saturating cast returning 0. `f64_clamp` passes NaN through (correctly matching
  `f64::clamp`), so the NaN had to be caught at the cast. New `_r_sat_u8` also
  saturates the high end.
- **`_ai_json_str_field` reported `PK_ERR_INVALID_PARAMETER` for a non-object
  document**, contradicting its own module contract and the sibling `serialize`
  family, which report `PK_ERR_PARSE` for bad shape. Bad shape is a parse
  failure; a missing field is a parameter failure.

### Documentation
- **`math.md`'s clearcoat formula double-counted the geometry term.** It read
  `f_coat = D F G / (4(n·v)(n·l))`, but `pbr_clearcoat_geometry` **is**
  `1/(4(n·v)(n·l))` — the implementation multiplies `D·F·G` and is right.
- **README's benchmark count** said 27; it is 36.
- **Corrected a 2.2.1 claim**: that entry said tests were added for "the 3 ported
  functions that had no test reference". The 2.2.1 sweep compared against
  `rust-old/` and so never examined Cyrius-only additions — 12 public functions
  still had no test, bench or example reference. Ten now do (see below); the
  wording is corrected in place.

### Tests
- Coverage for the previously unreferenced public functions: `spec_visible_min_nm`,
  `spec_visible_max_nm`, `photometry_k_m`, `observer_cmf` (distinct table per
  observer), `cie_2015_10deg_table`, `xyz_d50_white`, `stokes_intensity`,
  `stokes_diagonal_minus`, `spd_from_static` (asserts it *borrows* the caller's
  buffer rather than copying), and `prakash_set_log_level`.

### Refuted
Four claims did not survive verification and were dropped rather than acted on:
`ai_register_agent`'s unchecked sandhi handles (the failure modes are not
reachable as claimed), the README Quick Start manifest (built and run — it
works), and twice, `point_source_set`'s missing upper bound — the array is a
length-less raw buffer by the same contract as `spectrum_strip`, and
`interference_pattern` takes the count separately.

## [2.2.1] - 2026-08-12 — Port-completeness review against `rust-old/`

A systematic comparison of the Rust original against the Cyrius port, run
**before** anything gets deleted. The function-level port is complete; two real
gaps were found and closed, and one is reported rather than closed.

Suite **5457 → 5467** assertions; **4 examples ported** (a new `examples/` tree).

### Verified complete
- **All 282 Rust `pub fn` are accounted for.** 274 matched by name or the port's
  prefix convention; the remaining 8 are word-order renames that resolve:
  `classify_lens`→`lens_classify`, `radial_polynomial`→`zernike_radial`,
  `thin_lens_image_distance`→`lens_thin_image_distance`,
  `thick_lens_focal_length`→`lens_thick_focal_length`,
  `separated_lenses_focal_length`/`_bfd`→`lens_separated_*`,
  `cmf_table`→`observer_cmf`, and `init_with_level`→`prakash_set_log_level`
  (the `tracing_subscriber` setup has no Cyrius analogue; sakshi replaces it).
- **All 37 `pub struct` and 5 `pub enum` are present.**

### Added
- **`examples/` — the 4 Rust examples were silently dropped by the port.**
  Nothing referenced them: not the port plan, not CI, not the docs. Ported and
  now run by CI:
  - `basic_optics.cyr` — Snell, Fresnel, wavelength→RGB, Wien, thin lens
  - `rainbow.cyr` — dispersion through a raindrop; 9000-step minimum-deviation
    sweep per wavelength. Reproduces the physics: violet 40.29°, red 42.11°
  - `pbr_materials.cyr` — Fresnel-Schlick, Cook-Torrance dielectric vs metal,
    clearcoat, thin-film iridescence
  - `camera_lens.cyr` — a cemented doublet through the whole ray stack:
    paraxial properties (EFL 49.07 mm), marginal trace, sequential trace with
    per-surface reflectance, spot diagrams on/off-axis, OPD fan

  They `include "dist/prakash.cyr"` — the exact surface a consumer gets — so CI
  running them is an **end-to-end check of the published bundle**, not just of
  `src/`. Lint and fmt now cover `examples/` too.
- **Tests for the 3 RUST-ORIGIN functions that had no test reference**
  (the sweep compared against `rust-old/`; Cyrius-only additions were out of its
  scope and 2.2.2 closes those separately):
  `spd_end_nm`, `fresnel_integral_cs` (agreement with the separate `C`/`S`
  entry points across both branches and for negative x), and
  `pbr_clearcoat_distribution` (GGX lobe peaks at `n_dot_h = 1`, tighter when
  smoother).

### Notes
- ⚠ **An example silently redefined a library function.** A helper named `_r` in
  `rainbow.cyr` collided with `spectral_core`'s own `_r` inside the bundle —
  Cyrius globals are **last-one-wins with no diagnostic**, so the example
  overrode the library's helper. Harmless only because both happened to be
  identical. All example helpers are now prefixed (`_rb_`, `_pm_`, `_cl_`,
  `_ex_`) and each file says why.
- ⚠ **Benchmark coverage is the one gap left open**: the Rust suite had 180
  benchmarks against prakash's 36, and 131 Rust bench subjects have no Cyrius
  counterpart. Most are trivial scalar micro-benchmarks (`abbe_number`,
  `brewster_angle`, `critical_angle`, …) and 2.1.1 already added the expensive
  composites that actually dominate runtime. Filed on the roadmap rather than
  bulk-ported, because 131 more one-line scalar benches would add noise to
  `bench-history.csv` without changing a decision.

## [2.2.0] - 2026-08-12 — SIMD, and where it actually applies

Adds the `simd` stdlib fold and applies it to the one loop in prakash that
genuinely benefits. The larger result is negative and is recorded as such: most
of prakash's cost is transcendental and branchy, not elementwise-array, and the
stdlib has no vector transcendentals. Two of the three benchmark hot spots
cannot be vectorised at all with the available primitives.

Suite **5444 → 5457** assertions across **28 → 29** suites; benchmarks 35 → 36.

### Added
- **`simd` in `[deps] stdlib`**, and `pattern2d_normalized` now scales its grid
  with a single bulk `f64v_scale` instead of a per-element loop.
  Whole function on 64×64: **35.2 µs → 26.0 µs (−26%)**; the scale step itself
  **9.15 µs → 1.05 µs per 4096 elements (8.7×)**. The remainder is
  `pattern2d_max_intensity` and `pattern2d_new`'s zero-fill, neither of which has
  a SIMD form (see below).
- **`tests/simd.tcyr`** pins the contract that makes the swap safe: the result is
  **bit-identical** to the scalar loop — 512 mixed-magnitude values, plus ±0, ±inf,
  `DBL_MIN` and `DBL_MAX`, plus all 256 cells of a real pattern. Bit-fidelity to
  `rust-old/` is a core property of the port, so a toolchain change that made
  `f64v_scale` reassociate or fuse must fail a test rather than silently shift
  published optics results.
- **`wave/pattern2d_normalized_64x64`** benchmark (35 → 36).

### Fixed
- ⚠ **`f64v_scale` writes one f64 PAST the requested count when the count is
  odd** — it processes in pairs and rounds up. Measured for every odd n in 1..12.
  `pattern2d_normalized` passes `width * height`, which is odd for a 3×5 or 7×7
  pattern, so the naive call corrupted the 8 bytes after the grid. prakash now
  vectorises the even prefix and does the final element scalar; the suite pins
  both the overrun (so a toolchain fix is noticed) and that a 3×5 pattern
  normalizes correctly.

### Investigated and rejected
Each measured, not assumed — the same discipline as 2.1.2:

- **The typed `f64v2_*` / `f64v4_*` wrappers are SLOWER than scalar.** Per 4096
  elements: scalar 9.15 µs, `f64v2` **23.0 µs**, `f64v4` **20.3 µs**. Their ABI
  plus per-lane extraction costs more than the arithmetic saves. Only the raw
  `f64v_*` builtins are worth using.
- **Chunking loses most of the win**: `f64v_scale` called per 4 elements is
  2.83 µs/4096 against **1.05 µs** for one bulk call. It must span the range.
- **`memcpy` / `memset` are byte-at-a-time** in `lib/string.cyr` (`store8` in a
  `while`) — **7–8× SLOWER** than an 8-byte scalar loop (48.8 µs / 47.2 µs vs
  6.4 µs / 5.9 µs per 4096 f64). An earlier draft of this release used `memcpy`
  for the clone branch; it was a regression and was reverted.
- **The remaining hot spots cannot be vectorised** with what the stdlib provides:
  - `wave/interference_pattern_16x16` (108 µs) and `spectral/spd_blackbody`
    (9.8 µs) are dominated by per-element `hypot`/`sin`/`cos`/`exp`. There are
    **no vector transcendentals**.
  - `ray/spot_diagram` (28 µs) is branchy ray tracing, not an array kernel.
  - `pattern2d_max_intensity` needs a max reduction — **`f64v_max` does not
    exist** (nor `f64v_min`, `f64v_fill`, `f64v_sum`, `f64v_copy`).
  - `_spd_integrate` looks like a dot product, but the CIE CMF table is
    **interleaved** (x@0, y@8, z@16 per row, stride 24) so `f64v_dot` cannot read
    it, and a reassociated sum would not be bit-exact against `rust-old/` anyway.
  - The zero-fill loops have no `f64v_fill`, and `memset` is slower than the loop.

### Notes
- ⚠ **Toolchain constraint:** `f64v_scale` **segfaults when called from top-level
  statement scope**; it must be invoked from inside a function. Library code is
  unaffected (`pattern2d_normalized` is a function), but `.tcyr` suites run at
  top level, so `tests/simd.tcyr` routes every SIMD call through a helper.

## [2.1.2] - 2026-08-12 — hisab interop, measured

Settles both hisab adoption items. One shipped as a tested contract; the other
was investigated and does not apply. No behaviour changes, no signature changes —
`src/` is unchanged apart from documentation and one new test suite.

Suite **5424 → 5444** assertions across **27 → 28** suites.

### Added
- **`tests/hisab_interop.tcyr` — the `RayVec3` ↔ `HVec3` layout contract is now
  enforced.** Both are `{ x; y; z; }`, so a prakash vector **is** an hisab vector:
  all 26 of hisab's `hvec3_*` operations (dot, cross, normalize, reflect,
  project, angle, …) work on prakash vectors with **zero conversion**, and hisab
  results read back through the `RayVec3` accessors. The port has claimed this
  since 2.0.0 but nothing tested it — a field reorder or an added field in either
  project would have broken every consumer silently, at the point of a wrong
  number rather than a compile error. The suite pins:
  - `sizeof(RayVec3) == sizeof(HVec3)`, and the field **order** (x@0, y@8, z@16),
    which a size check alone would not catch
  - hisab ops on prakash vectors in both directions, with exact expected values
  - `hvec3_dot` bit-identical to prakash's inline dot
  - `ray_reflect_3d` agreeing with `hvec3_reflect` across **121 cases**, so a
    consumer may reach for either library's geometry and get the same answer

### Changed
- `src/ray_core.cyr` documents the interop guarantee at `struct RayVec3`, and why
  prakash does not use it internally.

### Investigated and rejected
- ⚠ **prakash does NOT call `hvec3_*` internally — measured, not assumed.**
  Routing the tracer's dot products through `hvec3_dot` (which is allocation-free
  and SIMD-backed, so it looked like a free win) cost **2–11%** across three runs:

  | Benchmark | inline | via `hvec3_dot` |
  |---|--:|--:|
  | `ray/trace_sequential` | 957–964 ns | 985–1068 ns |
  | `ray/trace_surface` | 329–334 ns | 340–360 ns |
  | `ray/fresnel_unpolarized` | 116–117 ns | 121–123 ns |

  `hvec3_dot` is two nested calls (`hvec3_dot` → `f64v_dot`) where the inline form
  is straight-line arithmetic; for a 3-element dot the call overhead exceeds any
  vectorisation gain. Reverted. `hvec3_reflect` is worse still for the hot path —
  it composes `hvec3_sub(hvec3_scale(…))`, **two allocations** where prakash's
  does one.
- ⚠ **hisab quadrature does not apply to the named targets.** hisab does ship
  `calc_integral_gauss5(f, a, b)`, `calc_integral_simpson` and
  `calc_adaptive_simpson`, but:
  - `_spd_integrate` is the **CIE-defined weighted sum** over the tabulated
    81-entry CMFs at 5 nm — the standard's method, not an approximation to
    improve. Replacing it would change published colour values and break 1168
    `spectral_cie` assertions.
  - `huygens_fresnel_1d` integrates a **caller-supplied discrete sample buffer**;
    there is no continuous integrand to hand a quadrature rule.
  - `spd_blackbody` **samples** 81 points, it does not integrate.

  `src/` contains **zero `fncall` sites** — no prakash function takes the callable
  integrand these routines require. A `spd_from_function(f, start, end)` entry
  point would be the one genuine fit; it is filed on the roadmap as a new
  capability, not as dependency adoption.

## [2.1.1] - 2026-08-12 — The audit's remaining defects and coverage gaps

Clears every item the 2.0.2 audit reproduced but deferred, plus the three coverage
gaps it identified. Suite **5361 → 5424** assertions; benchmarks **27 → 35**.
No signature changes to existing functions.

### Fixed
- **`f64_sin`/`f64_cos` returned the argument unchanged for |x| >= 2^63.** The x86
  `fsin`/`fcos` instructions are undefined past that point, so `f64_sin(1e300)`
  evaluated to `1e300` — an "intensity" far outside [-1, 1] that propagated
  silently through interference and slit calculations. Measured: correct through
  2^62, broken at 1e300 and at the infinities. New `_prk_sin` / `_prk_cos` in
  `error.cyr` return NaN past the limit so the loss is visible; every trig call
  site in `src/` routes through them and in-domain values are untouched.
  ⚠ Rust's libm would perform a Payne-Hanek reduction and return a real value —
  this is a deliberate divergence in favour of not fabricating one. At 2^63 a
  double's spacing exceeds 2048 against a period of 2π, so the argument no longer
  identifies a phase.
- **`planck_radiance` lost all precision for small arguments.** The port
  substituted a bare `exp(x) - 1` for Rust's `f64::exp_m1`, which returns exactly
  **0** once x drops below about 1e-16 — the entire result destroyed by
  cancellation. `_expm1` now uses Kahan's identity `(u-1)·x / ln(u)` with
  `u = exp(x)`, where the same `u` in numerator and denominator cancels the
  rounding error. Verified: `expm1(1e-18)` returns 1e-18 (was 0), `expm1(1e-14)`
  and `expm1(1e-6)` match the series, and `expm1(10)` is unchanged.
- **`point_source_new` could not build input for its only consumer.**
  `interference_pattern` indexes a contiguous `PointSource` array
  (`sources + i*sizeof(PointSource)`), but the constructor returns standalone
  allocations that are not contiguous — the test suite carried a private `_mksrc`
  helper to work around it. Added **`point_source_array_new(n)`**,
  **`point_source_set(arr, i, …)`** and **`point_source_at(arr, i)`**;
  `point_source_new` remains for a single standalone source and now says so.
- **46 constructor allocations stored through an unchecked result.** All are
  fixed-size (`alloc(sizeof(T))` and friends), so only heap exhaustion reaches
  them — but they returned an unguarded pointer, which meant a caller could not
  detect the failure at all. Each now returns 0.
  ⚠ The **10 private lazy-init table getters** in `spectral_cie` /
  `spectral_photometry` are deliberately left unguarded: their callers index the
  result immediately (`_cmf_x(t, i)`), so returning 0 would convert a clean
  segfault into a wild read. Documented rather than changed.

### Added
- **8 benchmarks for the expensive composites**, which the suite had never
  measured (27 → 35). The audit was right that this was hiding the real cost:

  | Benchmark | avg |
  |---|--:|
  | `wave/interference_pattern_16x16` | 107.9 µs |
  | `ray/spot_diagram` | 27.9 µs |
  | `spectral/color_rendering_index` | 11.1 µs |
  | `spectral/spd_blackbody` | 9.8 µs |
  | `spectral/luminous_flux` | 3.7 µs |
  | `spectral/spd_to_xyz` | 1.5 µs |
  | `ray/trace_sequential` | 932 ns |
  | `ray/trace_surface` | 327 ns |

  `interference_pattern` alone is **7× the slowest previously-benchmarked
  operation** (`diffraction_pattern_2d_8x8`, 15.4 µs). `tests/prakash.bcyr` now
  includes `spectral_photometry` and `ray_simulate`, which it had never compiled.

### Tests
- **`trace_surface`'s five error branches are now all exercised** — previously
  only the aperture case was, leaving the four geometry-miss paths the whole
  tracing stack depends on untested: plane-parallel ray, plane behind the ray,
  sphere missed (negative discriminant), and sphere entirely behind. Plus a
  control that a successful trace clears a stale `err_out`.
- **Mueller accessors: full 16-element set/get roundtrip**, including that every
  `(i, j)` addresses a distinct slot (no aliasing) — they had no direct tests
  before 2.0.2 added the bounds cases.
- New coverage for the `PointSource` array API, the trig domain guard (including
  a 2^62 control just below the limit), and `expm1` at 1e-18 / 1e-14 / 1e-6.

## [2.1.0] - 2026-08-12 — Error channels for the deserialization surface

2.0.2 stopped the `*_from_json` family from crashing or fabricating on malformed
input, but left it unable to say **why** a decode failed — it returned a bare `0`,
which broke the library's own convention in `error.cyr` ("functions return
`PK_ERR_NONE` on success or a negative `PK_ERR_*` code on failure"). This release
closes that gap.

Suite **5334 → 5361** assertions across 27 suites.

### Breaking
- **Every `*_from_json` takes a trailing `err_out` pointer.** Nine functions:

  | Function | Was | Now |
  |---|---|---|
  | `rgb_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `medium_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `sellmeier_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `lens_type_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `polarization_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `prescription_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `spd_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `ai_daimon_config_from_json` | `(json, len)` | `(json, len, err_out)` |
  | `ai_hoosh_config_from_json` | `(json, len)` | `(json, len, err_out)` |

  **Migration** — pass the address of a local and test it, exactly as the rest of
  the library already works:

  ```cyrius
  # before (2.0.2)
  var c = rgb_from_json(data, len);
  if (c == 0) { ... }                  # failed, reason unknown

  # after (2.1.0)
  var e = 0;
  var c = rgb_from_json(data, len, &e);
  if (prakash_is_err(e) == 1) { ... }  # e says which of the three below
  ```

  The return value is unchanged in every case (`0` on failure;
  `lens_type_from_json` still returns `LENS_TYPE_INVALID`), so a caller that only
  checks the return value needs nothing but the extra argument.

### Added
- **`PK_ERR_PARSE`** (`-9`) — the input bytes are not well-formed JSON, or the
  document is not the type the decoder needs. Distinct from
  `PK_ERR_INVALID_PARAMETER`, which now means the document parsed but a required
  field is absent or of the wrong type. **Bad bytes vs. wrong schema** is the
  distinction a caller actually needs, and the suite asserts the two are
  reported separately.
- The three codes the family emits: `PK_ERR_PARSE`,
  `PK_ERR_INVALID_PARAMETER`, and `PK_ERR_ALLOCATION` (for a caller-sized buffer
  that could not be allocated — `spd_from_json`'s sample array,
  `prescription_new`, and the `ai` config handles).

### Changed
- `err_out` doubles as the failure accumulator inside a decoder: each field
  helper writes its own code and success never writes, so several fields are read
  in a row and the slot is tested once. Success always clears the slot to
  `PK_ERR_NONE` on entry, so a stale code from an earlier call cannot be mistaken
  for a fresh failure — asserted directly.
- **`ai_daimon_client_new` and `ai_register_agent` now report allocation failures
  as `PK_ERR_ALLOCATION`** rather than `PK_ERR_INVALID_PARAMETER`; the arguments
  were fine, the memory was not there. `ai_daimon_client_new`'s "never fails"
  comment was false as of 2.0.2 and is corrected.

## [2.0.2] - 2026-08-12 — Audit release: crashes, fabricated results, and a corrupted round-trip

A full P(-1) hardening sweep of the 2.0.1 tree across six dimensions — allocation
safety, error channels, untrusted input, numerical fidelity against `rust-old/`,
API/doc accuracy, and coverage — with every candidate finding handed to an
independent skeptic instructed to **refute** it. Two findings were refuted and
dropped; several had their severity or trigger corrected by the verifier.

No API signature changed, so this is a drop-in upgrade. Suite **5251 → 5334**
assertions across **26 → 27** suites (new `tests/hardening.tcyr` with 71, plus 12
added to `tests/ai.tcyr`).

**Every defect below was reproduced against 2.0.1 before it was fixed**, and the
crash cases were reproduced as an actual `SIGSEGV` (exit 139) from a public entry
point — not inferred from reading. `tests/hardening.tcyr` re-runs each one.

### Security
- **Seven public entry points aborted the process on malformed input.**
  `medium_from_json`, `lens_type_from_json`, `prescription_from_json` (all in
  `serialize`) and `ai_daimon_config_from_json` / `ai_hoosh_config_from_json`
  (in `ai`) dereferenced null and SIGSEGVed on JSON that merely lacked a required
  field or gave it the wrong type — `{}`, `{"endpoint":42}`, `not json` all
  sufficed. Every bayan accessor returns 0 for a missing or wrong-typed node and
  `str_data(0)` is `load64(0)`. These are the deserialization paths, i.e. exactly
  where untrusted bytes arrive. All now validate and fail safely.
- **Unchecked allocations turned a size request into a process abort.**
  `alloc` returns 0 past `ALLOC_MAX` (2 GiB) *and on heap exhaustion*, and none
  of the pattern/zernike allocation sites checked it before storing through the
  result. The cheapest trigger took two scalar arguments:
  `psf_diffraction_limited(8193, 100.0)` — the power-of-two padding rounds 8193
  to 16384, making the 16-byte-per-cell FFT grid 4 GiB. Guarded in
  `pattern2d_new`, `diffraction_pattern_2d`, `diffraction_pattern_circular`,
  `psf_from_wavefront`, `_pat_fft2d`, `spectrum_strip`, `spectrum_strip_range`,
  `zernike_wf_to_grid`, `point_source_new` and the `ai` constructors.
- **Size computations could overflow before reaching `alloc`.**
  `pattern2d_new(1, 2305843009213693953)` wrapped `width*height*8` to 8, allocated
  an 8-byte buffer, and then wrote 2^61 f64s through it. New `_pat_dims_bad`
  screens non-positive dimensions, multiplication overflow, and the `ALLOC_MAX`
  budget *before* the product is formed. `_pat_npot` no longer doubles into a
  negative.
- **`ai_register_agent` POSTed to a corrupted URL.** `str_cat` returns a `Str`
  whose buffer has no NUL terminator, but sandhi consumes the URL as a cstring
  and read off the end. Now terminated via `str_cstr`.

### Fixed
- **`pattern2d_get`/`pattern2d_set` and `mueller_get`/`mueller_set` did no bounds
  checking**, so an out-of-range index read or wrote outside the buffer — the
  Rust original used a checked `[[f64; 4]; 4]` and `Vec`. Reads now return 0.0 and
  writes are refused with **`PK_ERR_INVALID_PARAMETER`** — a named code, not a
  bare `-1`, which is already `PK_ERR_TIR` and would have reported "total
  internal reflection" for an out-of-range matrix index.
- **`spd_at` read `values[-1]` on a degenerate SPD.** With `len = 0` and
  `step = 0`, `idx_f` is `0/0 = NaN`, which reached the `idx >= len - 1` branch
  and loaded 8 bytes before the buffer. (The Rust original indexed a `Vec` and
  panicked rather than reading out of bounds.)
- **Malformed JSON silently fabricated a valid-looking result.** `rgb_from_json`
  on garbage returned `Rgb(0,0,0)` — indistinguishable from a legitimate black —
  because bayan returns 0 for a missing node and 0 *is* the bit pattern for 0.0.
  All `*_from_json` now return 0 on failure; `lens_type_from_json` returns the new
  `LENS_TYPE_INVALID`, since 0 was already `LENS_CONVERGING`.
- **A flat optical surface was corrupted by a JSON round-trip.** JSON has no
  infinity literal, so bayan encodes a non-finite f64 as `null`, and the decoder
  read it back as 0.0 — turning a plano surface (radius `+inf`, *zero* curvature)
  into a radius-0 surface (*infinite* curvature), the exact physical inverse.
  A plano-convex lens, one of the most common elements, hit this. `radius` now
  restores `+inf` from `null`.
- **Three math boundaries diverged from Rust**, because `ganita_f64_pow` is
  `exp(n*ln(base))` and the x87 `exp` returns NaN for an infinite argument:

  | expression | 2.0.1 | Rust | 2.0.2 |
  |---|---|---|---|
  | `pow(0.0, 2)` | NaN | 0.0 | 0.0 |
  | `exp(-inf)` | NaN | 0.0 | 0.0 |
  | `exp(+inf)` | NaN | +inf | +inf |

  New `_prk_pow` / `_prk_exp` shims in `error.cyr` carry Rust's semantics; all
  call sites route through them and finite arguments are delegated unchanged.
  The reachable consequences: `pbr_distribution_charlie` returned **NaN at the
  specular peak** (`n_dot_h = 1`, where `sin_theta` is 0) instead of 0.0, and
  `atm_atmospheric_transmittance` returned NaN instead of 0.0 at saturation.
- **`color_temperature_to_rgb`** tested `temp > 66` where Rust tests
  `temp <= 66` and takes the else branch. Identical for finite input, but on a
  NaN both comparisons are false and Rust computes while the port returned 1.0.
  Now negated to match (and to match `bridge.cyr`, which already did).

### Performance
- **Two hot paths allocated per call into an allocator that never frees.**
  `zernike_wf_evaluate` took a 16-byte scratch buffer on every call and is called
  once per grid cell by `zernike_wf_to_grid`, so a grid leaked more memory than it
  returned; `fresnel_integral_c`/`_s`/`_cs`/`fresnel_edge_intensity` did the same
  per call. Both now use stack locals via `&`-pointers — no allocation.
  - `wave/fresnel_integral_c`: 157 ns → **136 ns (−13%)**
  - `wave/zernike_poly`: 110 ns → 103 ns
- **The added guards cost nothing measurable.** Despite per-call bounds checks in
  `pattern2d_set` (invoked once per cell), `wave/diffraction_pattern_2d_8x8` is
  15.888 µs → 15.400 µs, and every other row is flat or slightly faster. Full
  27-benchmark run recorded in `bench-history.csv` / `benchmarks.md`.

### Added
- **`PK_ERR_ALLOCATION`** (`-8`) — an allocation was refused because the request
  exceeds `ALLOC_MAX`, the size computation overflowed, or the heap is exhausted.
  Distinct from `PK_ERR_INVALID_PARAMETER`: the arguments were sane, the memory
  was not there. Every status-returning site added in this release now returns a
  named `PK_ERR_*` code, per `error.cyr`'s stated convention.

### Changed
- **`#must_use`** added to ten pure functions that lacked it (`prakash_is_err`,
  `prakash_is_ok`, the five `spec_*` constants, the three `fraunhofer_*` lines)
  plus `mueller_get`.
- **Removed dead code**: `_atm_n_air` had no caller (the Rayleigh prefactor it
  documents is a compile-time constant).

### Documentation
- **`docs/architecture/math.md` had three wrong formulas**, each verified against
  both the implementation and `rust-old/`: the Petzval radius read `R_p = -1/(2Σ)`
  where the code computes `-1/Σ`; the McCamy CCT denominator was `(y - 0.1858)`
  where both the code and the published formula use `(0.1858 - y)`; and the
  double-slit intensity omitted the factor of 4.
- **README** advertised a CIE illuminant `E` that does not exist (only A, D50,
  D65, F2, F11 are implemented).
- **`num_ifft`** was described as part of prakash's hisab surface; the library
  calls only `num_fft` (the test suite exercises `num_ifft`).
- ⚠ **Corrected two claims that shipped in the tagged 2.0.1 entry**: that `cyrius
  deps` hard-errors on a sidecar mismatch, and that the over-reporting sidecar
  would force math-only consumers to compile TLS. Both came from the upstream
  issue report rather than measurement, and neither reproduces on cyrius 6.5.20
  (a consumer declaring fewer folds resolves cleanly; a bogus fold name in the
  sidecar raises no error). The 2.0.1 entry below carries an amendment note. The
  sidecar fix stands; its blast radius does not.

## [2.0.1] - 2026-08-12 — Toolchain and dependency refresh

Maintenance release: Cyrius `6.4.10` → **`6.5.20`**, hisab `2.6.8` → **`2.11.1`**,
sakshi `2.4.2` → **`2.4.10`**. No optics behaviour changes — all **5251 test
assertions across 26 suites** pass unchanged, and both bundles differ from 2.0.0
only by the version stamp and one dependency-driven rename.

### Fixed
- **serialize / ai** — `bayan_json_v_parse_str(buf, len)` was renamed upstream to
  **`bayan_json_v_parse_buf(buf, len)`** (bayan 1.3.0); the old name no longer
  exists, which broke the `serialize` and `ai` suites with `undefined function`.
  Updated all 10 call sites (7 in `src/serialize.cyr`, 3 in `src/ai.cyr`).
  Semantics are identical — the rename was forced by Cyrius's `X_str` overload
  dispatch, which silently rewrote `bayan_json_v_parse(someStr)` into a 1-arg
  call to the 2-arg `_str` function. prakash always called the explicit
  `(buf, len)` form, so it never hit that mis-dispatch; this is a pure rename.
- **`dist/*.deps` sidecars described the wrong bundles.** These files name the
  stdlib folds each published bundle needs. Cyrius 6.5.10 made the **base**
  bundle's sidecar `[deps] stdlib` ∪ include-scan while **profile** bundles keep
  a pruned inference — a rule that assumes the base bundle is the widest.
  prakash is inverted (`[lib]` is the narrow math-only core; `[lib.ai]` is the
  wide one), so `dist/prakash.deps` advertised the whole sandhi/net/TLS stack
  that `[deps] stdlib` must declare for `src/ai.cyr` — despite the core bundle
  referencing **none** of it (verified by symbol scan) — while
  `dist/prakash-ai.deps` listed only `syscalls io`, omitting sandhi entirely.

  prakash now owns both via **`scripts/sync-deps-sidecar.sh`** (core = declared
  stdlib − the AI-only folds = 18; ai = declared stdlib in full = 27), following
  the precedent setu set for the same upstream issue. CI runs it after `distlib`
  and fails on drift, plus a **core-bundle-is-TLS-free** symbol scan.
  `.gitignore` no longer lists `dist/*.deps` — they were ignored *and* tracked,
  an incoherent state; they are deliberately tracked.

  ⚠ **Scope, measured rather than assumed:** the sidecar is published metadata,
  **not** an enforced contract. Against cyrius 6.5.20, a consumer declaring fewer
  folds than the sidecar lists still resolves cleanly (exit 0); a bogus fold name
  in the sidecar raises no error; and the folds vendored into a git-dep consumer
  are driven by prakash's own `cyrius.cyml`, not by the sidecar. So no consumer
  was actually forced to compile TLS. The upstream issue report describes a
  hard-error behaviour that does not reproduce here.

  ⚠ **This paragraph is an amendment.** As tagged, 2.0.1 asserted that `cyrius
  deps` hard-errors on a sidecar mismatch and that the over-reporting sidecar
  would force math-only consumers to compile TLS. Both claims were taken from the
  upstream issue report rather than measured, and both are wrong for cyrius
  6.5.20; they were corrected while preparing 2.0.2. The sidecar fix itself
  stands — published metadata should be true — but its blast radius does not.

### Changed
- **toolchain** — Cyrius `6.5.20`. `lib/` re-vendored via `cyrius lib sync --full`
  (99 → 102 files; adds `async_win.cyr`, `thread_macos.cyr`, `unicode/`), and
  `cyrius.lock` regenerated (99 → 108 locked deps, all verifying).
- **hisab** `2.6.8` → `2.11.1`. prakash's surface is unchanged — `num_fft` /
  `num_ifft`, both still returning `HSB_ERR_NONE` (0). The 2.6.8
  collision-hardening properties this port depends on still hold. Scanned for
  global collisions against the larger bundle (509 prakash fns / 31 globals vs
  912 / 220 in hisab): **none**, in all four name cross-products — which matters
  because Cyrius globals are last-one-wins with no diagnostic.
- **sakshi** `2.4.2` → `2.4.10`, matching what the 6.5.20 stdlib bundles; this
  clears the `./lib/ shadows version-pinned …` warning.
- **`scripts/bench-history.sh`** — the generated `benchmarks.md` header now warns
  that the Δ column spans the 6.5.20 harness change and is not like-for-like.

### Performance
- **No prakash code changed, but every benchmark reports a much lower number.**
  Cyrius 6.5.20's harness measures its own timer floor (~1.32–1.35 µs) and
  subtracts it from every sample; previously that fixed cost was included in each
  reading. Scalar benches therefore drop ~90% (e.g. `pbr/fresnel_schlick`
  1.341 µs → 17 ns) **without getting faster**. Verified by reconstruction: the
  old overhead derived from the near-zero-cost rows is ~1,320 ns, and applying it
  to `atmosphere/sky_color_rgb` predicts 967 ns against 965 ns measured.
  To compare any pre-6.5.20 row, subtract ~1.32 µs from it first.
- **The real Rust-vs-Cyrius gap is now measurable: 3.2×–19.7×, median ~7.2×** —
  not the 60×–1,300× the old instrument implied.
  `docs/benchmarks-rust-v-cyrius.md` is rewritten against true op cost. The
  compute-bound FFT row, which the floor never touched, is unmoved (~3× → 2.8×),
  which cross-checks the correction.
- ⚠ **`serialize/rgb_to_json` regressed ~2×** (floor-corrected ~1,520 ns → ~3,400 ns),
  reproduced across two runs. Cause is upstream: bayan 1.4.1 rebuilt the
  serializer so each append routes through an allocator variant with per-append
  failure propagation (`_jb_append_string` → `_jb_append_string_a(default_alloc(), …)`).
  prakash's `rgb_to_json` body is unchanged. Math paths are unaffected; tracked on
  the roadmap.

## [2.0.0] - 2026-07-06 — Full port to the Cyrius systems language

prakash is rewritten from Rust to **Cyrius**, the AGNOS systems language. Every
optics module — ray, spectral, wave, lens, PBR, atmosphere, bridge, AI, plus
error/logging — was translated line-by-line from the original Rust source
(retained in-tree under `rust-old/` as the translation reference) into
hand-verified Cyrius. **25 science modules, 5251 test
assertions across 26 suites, and 27 benchmarks are green.** The math is
bit-faithful to the Rust original: f64 constants are encoded as exact ratios or
IEEE-754 hex bit patterns, `powi` replicates the compiler's square-and-multiply,
and left-associative fold order is preserved so results match to the ULP. Every
module was checked by an adversarial multi-agent verification pass.

This is a hard break: consumers no longer link a Rust crate — they include a
self-contained Cyrius bundle. soorat, kiran, and ranga remain Rust for now; the
`dist/prakash*.cyr` bundle is the interop surface until they port.

### Breaking
- **Language & ABI** — the entire library is reimplemented in Cyrius. There is no
  Rust crate, no `Cargo.toml`, no crates.io publish. The Rust API (methods,
  generics, traits, `Result<T>`, `Option<T>`, `Cow`, `Vec`) is replaced by flat
  Cyrius **free functions**. Migration: link a bundle and call the `*_` functions.
  - `Result<f64>` → an `err_out` pointer parameter (`store64(err_out, PK_ERR_*)`,
    returns 0 on error); `Option<T>` → returns `1`/`0` plus an out-pointer.
  - Tuples / `[f64; N]` returns → caller-supplied out-pointer buffers.
  - `f64` values are IEEE-754 bit patterns in `i64`; all arithmetic goes through
    `f64_add`/`f64_mul`/`f64_sqrt`/… (comparisons return `1`/`0`).
  - Structs are heap-allocated (`alloc(sizeof(T))` + `#derive(accessors)`); enums
    become tag constants.
- **error constants** — namespaced `PK_ERR_*` (`PK_ERR_NONE`, `PK_ERR_TIR`,
  `PK_ERR_DIVISION_BY_ZERO`, …) so they never collide with a dependency's globals
  under Cyrius's last-one-wins global rule. `PK_ERR_NONE` is 0.

### Added
- **Two distlib bundles** — `cyrius distlib` emits `dist/prakash.cyr` (math-only,
  no TLS) and `cyrius distlib ai` emits `dist/prakash-ai.cyr` (same core **plus**
  the daimon/hoosh AI client, which pulls the sandhi HTTP/TLS stack). Consumers
  pick one — mirroring the old optional `ai` cargo feature.
- **logging** — the Rust `tracing::trace!` diagnostics are ported onto **sakshi**:
  `prakash_set_log_level(level)` (SK_ERROR=1 … SK_TRACE=5, default SK_INFO leaves
  traces off) and 31 operation-entry `_prk_trace` markers. sakshi_trace is
  compile-elidable and runtime-guarded — zero measured overhead when disabled.
- **serialization** — `src/serialize.cyr` reimplements serde_json roundtrips on
  **bayan** (`*_to_json` / `*_from_json`) for the seven tested types (rgb, medium,
  sellmeier, lens_type, polarization, prescription, spd). Float rendering is
  6-decimal (roundtrips checked to ~1e-5).
- **benchmarking** — `tests/prakash.bcyr` (27 benches across every module) plus
  `scripts/bench-history.sh`, which records a CSV history and a 3-point trend
  `benchmarks.md`.

### Changed
- **Dependency stack** — first-party **hisab** (git dep, tag 2.6.8) supplies
  Complex + FFT (`num_fft`/`num_ifft`) for `wave/pattern`; **ganita** (stdlib)
  supplies transcendentals and linear algebra; **bayan** replaces serde_json;
  **sandhi** replaces reqwest/tokio for the AI client's blocking HTTP POST;
  **sakshi** replaces `tracing`. No external Rust crates remain.
- **toolchain** — Cyrius `6.4.10`; `VERSION` is the single source of truth
  (`cyrius.cyml` pulls it via `${file:VERSION}`).

### Removed
- **Rust build system** — `Cargo.toml`, `criterion` benches, `cargo`-based CI, and
  the crates.io publish flow. The Rust source itself is retained in-tree under
  `rust-old/` as a translation reference (to be removed a couple releases out) and
  is also preserved in pre-2.0 git tags.
- **bijli-backend feature** — already dropped in 1.2.0; the port keeps optics math
  self-contained (the `bridge` module exposes primitive-value cross-crate hooks).

## [1.2.0]

### Added
- **bridge** — cross-crate primitive-value bridges for bijli (EM frequency/wavelength conversion, E-field to intensity, Cauchy refractive index), tara (stellar temperature to RGB, B-V color index, spectral class, absolute magnitude to luminosity), badal (density to Rayleigh scale, humidity to Mie scale, cloud cover to diffuse fraction, visibility to extinction)

### Removed
- **bijli-backend feature** — removed direct bijli dependency and all `#[cfg(feature = "bijli-backend")]` code. Cross-crate coupling now uses primitive-value bridges instead. Removed: bijli type re-exports (JonesVector, GaussianBeam, AbcdMatrix, etc.), From impls between prakash/bijli types, Snell/Fresnel/Brewster delegation to bijli. All optics math is now self-contained in prakash.

### Updated
- iri-string 0.7.11 -> 0.7.12

## [1.1.0] - 2026-03-25

### Changed — P1 Post-V1.0 Audit
- **Polarization consolidation**: added `From<Polarization> for StokesVector` (Jones → Stokes conversion)
- **Duplicate function docs**: cross-referenced `diffraction_limit`/`rayleigh_criterion` and `beer_lambert`/`volume_transmittance`
- **Spd zero-alloc illuminants**: `Spd.values` changed from `Vec<f64>` to `Cow<'static, [f64]>`; illuminant functions now borrow static data via `Spd::from_static()`
- **`#![warn(missing_docs)]`** enabled — all public items now documented
- **Wavelength parameter ordering**: standardized wavelength-first convention across all wave/diffraction functions (`single_slit_intensity`, `double_slit_intensity`, `grating_maxima`, `airy_pattern`, `path_to_phase`, `fraunhofer_rect`, `fresnel_number`, `fresnel_parameter`, `coating_reflectance`, `multilayer_reflectance`)
- **Unit-suffix convention** documented in lib.rs: `_nm`/`_m`/`_um` for specific units, unsuffixed for generic

### Updated
- hisab 0.22 → 1.1
- criterion 0.5 → 0.8 (migrated from `criterion::black_box` to `std::hint::black_box`)
- reqwest 0.12 → 0.13 (switched from native-tls to rustls)

### Added — Bijli EM Backend (`bijli-backend` feature)
- **Dependency**: bijli 0.24 (path dep during development, optional `bijli-backend` feature, default on)
- **Scalar optics delegation**: `snell`, `critical_angle`, `brewster_angle`, `fresnel_normal`, `fresnel_unpolarized` delegate to bijli's EM-correct implementations with trig-free Fresnel variants
- **Constants**: `SPEED_OF_LIGHT` re-exported from `bijli::field` (single source of truth)
- **Polarization bridge**: bidirectional `From` impls for `StokesVector` and `MuellerMatrix`, `From<Polarization> for JonesVector`
- **New re-exports**: `JonesVector`, `JonesMatrix`, `Complex` (Jones formalism), `GaussianBeam`, `AbcdMatrix`, `ResonatorStability` (beam optics), `mie`, `MieResult`, `em_rayleigh_cross_section` (exact Mie scattering)
- **Material bridge**: `Medium::permittivity()` (n² = ε_r)
- **Error bridge**: `From<BijliError> for PrakashError`
- **Fallback**: all original implementations retained behind `#[cfg(not(feature = "bijli-backend"))]`

### Added — P1 Accuracy & Completeness (from physics research audit)
- **Planck numerical stability**: replaced `exp()-1.0` with `exp_m1()`, Wien approximation for x>500, T≤0 guard
- **Complex Fresnel equations**: `ComplexMedium` type, `fresnel_s_complex`/`fresnel_p_complex`/`fresnel_unpolarized_complex`/`fresnel_normal_complex` for metals and absorbing media. Presets: gold, silver, copper, aluminum at 550nm
- **Zernike polynomials** (`wave::zernike` module): radial polynomial R_n^m, full Z_n^m evaluation, Noll index ↔ (n,m) conversion, `ZernikeWavefront` (evaluate, to_grid, RMS error, peak-to-valley, Strehl ratio), named constructors (defocus, spherical, coma_x/y, astigmatism_0/45)
- **Polarization ray tracing**: `trace_sequential_polarized` tracks cumulative s/p Fresnel transmittance per surface, `PolarizedTraceHit` output with R_p/R_s ratio

### Added — Stack Integration
- **bijli 1.0**: upgraded from path dep to registry `bijli = "1"`, added `maxwell` feature
- **bijli wave re-exports**: `radiation_pressure_absorbed/reflected`, `poynting_vector`, `momentum_density`, `plane_wave_intensity`
- **bijli maxwell re-exports**: `wave_speed`, `impedance`, `free_space_impedance`, `refractive_index`
- **hisab FFT consolidation**: replaced inline Cooley-Tukey FFT in `wave::pattern` with `hisab::num::fft`

### Changed — Refactoring
- `ray/mod.rs` split: extracted `ray/fresnel.rs` (Fresnel + Brewster + ComplexMedium + Beer-Lambert)
- `wave/mod.rs` split: extracted `wave/coherence.rs`, `wave/airy.rs`, `wave/fabry_perot.rs`
- No file over 1,021 lines (down from 1,313 max)

### Tests
- 702 unit tests, 34 integration tests, 8 doc tests = 744 total (up from 598 + 10)
- Property-based tests (proptest): 8 properties covering Snell reversibility, Fresnel symmetry, Planck positivity, Beer-Lambert bounds, Zernike pupil, wavelength roundtrip, complex Fresnel dielectric equivalence
- Doc tests: 8 across all modules (ray, wave, spectral, lens, pbr, atmosphere, zernike)

## [1.0.0] - 2026-03-24

### Added — atmosphere V0.25: Atmospheric Optics
- Rayleigh scattering: cross-section (λ⁻⁴), sea-level coefficient, altitude-dependent coefficient, phase function
- Mie scattering: sea-level coefficient, altitude-dependent coefficient, Cornette-Shanks phase function (improved Henyey-Greenstein)
- Air mass: Kasten & Young (1989) formula (accurate through horizon)
- Optical depth: Rayleigh (wavelength-dependent), Mie, total atmospheric transmittance
- Sky color: single-scattering RGB model (Rayleigh + Mie), per-wavelength radiance
- Sunlight color: atmospheric transmittance filter (overhead white → sunset red)
- Sunset/sunrise gradient: view-angle-dependent sky color with sun/view path attenuation
- Scattering angle utility (zenith/azimuth → angular separation)
- New `atmosphere` feature gate

### Changed — V1.0: Stable Release
- API review: renamed `fresnel_c`/`fresnel_s`/`fresnel_cs` (diffraction integrals) to `fresnel_integral_c`/`fresnel_integral_s`/`fresnel_integral_cs` to resolve name collision with Fresnel reflectance functions in `ray` module
- API review: renamed `atmosphere::rayleigh_phase` to `atmosphere::phase_rayleigh` for consistency with `pbr::phase_rayleigh`
- API review: renamed `coating_reflectance` params from `n1/n2/n3` to `n_incident/n_coating/n_substrate`
- Documentation: added `///` doc comments to all ~24 previously undocumented public items (Medium constants, Rgb/Xyz constructors, StripColor fields, etc.)
- README: full rewrite with module table, feature flags, examples, architecture, consumer crates

### Added — examples V0.29: Examples
- `rainbow`: physically accurate rainbow via Sellmeier water dispersion, minimum deviation angles, ANSI color spectrum
- `camera_lens`: cemented doublet prescription, paraxial analysis, full trace, spot diagrams, OPD fan, recursive ghost reflections
- `pbr_materials`: Fresnel-Schlick vs angle, Cook-Torrance roughness sweep, clearcoat blend, iridescence, SSS profiles, sheen, phase functions, importance sampling

### Added — wave/pattern V0.28: Pattern Computation
- 2D diffraction pattern from arbitrary aperture via radix-2 Cooley-Tukey FFT (inline, no external dep)
- Circular aperture diffraction pattern (generates Airy pattern)
- N-source interference pattern on 2D grid (complex amplitude summation with 1/r falloff)
- Visible spectrum RGB strip generator (full 380–780nm range + custom wavelength range)
- PSF from wavefront error: pupil function × exp(i·k·OPD) → 2D FFT → intensity
- Diffraction-limited PSF convenience function
- `Pattern2D` grid type with get/set, max_intensity, normalized view

### Added — ray/system V0.27: Optical Bench
- Paraxial ray trace (y-nu method): `ParaxialRay`, `paraxial_refract`, `paraxial_transfer`, `paraxial_trace`
- Prescription builder: `Prescription` with fluent `.add_surface()` API, `to_trace_surfaces()`, `to_paraxial_surfaces()`
- System cardinal point finder: `find_system_properties()` — EFL, BFD, FFD, power, pupil positions from paraxial marginal ray trace
- Common prescriptions: `prescription_biconvex`, `prescription_planoconvex`, `prescription_doublet` (achromatic)
- Full serde support for `Prescription` and `PrescriptionSurface`

### Added — ray/simulate V0.26: Simulation Primitives
- Recursive ray tracer: follows both reflected and refracted paths at each interface, energy tracking, configurable max depth and min energy threshold
- Ray fan generators: meridional (y-z plane), sagittal (x-z plane), radial bundle (concentric rings), all with field angle support
- Spot diagram: traces ray bundle through optical system to image plane, computes RMS spot radius
- Optical path length/difference (OPD): per-ray OPL through system, OPD relative to chief ray, full fan OPD computation

### Changed — Code Quality & Performance Audit
- `#[must_use]` on all 190+ public pure functions across all modules
- `#[non_exhaustive]` on `SurfaceShape` and `LensType` enums (were missing)
- `tracing::trace!` instrumentation on key entry-point functions
- Error variants `DivisionByZero` and `InvalidParameter`: `String` → `Cow<'static, str>` (zero-alloc for static messages)
- `cook_torrance`: added explicit `h_dot_v` parameter (was using `n_dot_h` approximation)
- `MuellerMatrix`: added `Serialize`/`Deserialize` derives
- `Polarization::circular_right/left`: now `const fn` using `FRAC_1_SQRT_2`
- Performance: `snell_3d` inlined refraction (eliminated duplicate trig), `fresnel_unpolarized` cos(asin(x))→sqrt, `sin_cos()` in 5 functions, `fresnel_integral_cs` combined function, `lambert_diffuse` div→mul, precomputed Rayleigh prefactor, illuminant data as `pub const` arrays
- Canonical `RGB_WAVELENGTHS_NM`/`RGB_WAVELENGTHS_M` constants in spectral module (650/550/450nm)
- Test suite: 487 → 608 tests
- Benchmarks: 137 → 162 functions

### Quality
- 608 tests (598 unit + 10 integration), 162 criterion benchmarks
- Zero `unwrap()`/`panic!()` in library code
- `#[must_use]` on all 190+ pure functions, `#[non_exhaustive]` on all public enums
- `tracing` instrumentation on key entry points
- Full P(-1) scaffold hardening + development loop audit

## [0.23.3] - 2026-03-23

### Added — wave V0.3: Wave Optics Expansion
- Coherence: temporal coherence length/time, spatial coherence angle/area, coherence ratio
- Circular aperture diffraction: Bessel J₁ (Abramowitz & Stegun rational approximation), Airy pattern, first zero, Rayleigh criterion
- Fabry-Pérot interferometer: transmittance (Airy function), finesse, FSR (Hz and wavelength), resolving power
- Stokes vectors with 7 polarization state constructors and degree of polarization
- Mueller matrices: identity, horizontal/vertical polarizer, arbitrary-angle polarizer, quarter/half-wave plates, general retarder, rotation, matrix multiply, chain application
- Birefringent materials: calcite, quartz, rutile, mica presets; retardation, quarter/half-wave thickness, Mueller generation
- Fraunhofer diffraction: rectangular aperture, 1D arbitrary aperture (numerical DFT)
- Fresnel diffraction: Fresnel number, Fresnel C(x)/S(x) integrals, straight-edge intensity, Fresnel parameter, Huygens-Fresnel 1D numerical integral
- Anti-reflection coatings: ideal AR index, quarter-wave thickness, single-layer reflectance, V-coat, multi-layer transfer matrix method

### Added — pbr V0.4: Advanced PBR
- Anisotropic GGX NDF and Smith geometry (directional roughness)
- Sheen: Charlie distribution (Estevez & Kulla 2017) and Ashikhmin velvet model
- Clearcoat: GGX distribution, fixed-IOR Fresnel, Kelemen geometry, energy-conserving blend
- Subsurface scattering: Burley normalized diffusion profile, Gaussian profile, SSS diffuse term, thin-slab transmittance
- Iridescence: thin-film Fresnel (Airy formula) at single wavelength and RGB, angle/thickness/wavelength-dependent color
- Volumetric scattering: Henyey-Greenstein phase function, Rayleigh phase, isotropic phase, extinction, transmittance, single-scatter albedo, in-scattering
- GGX importance sampling: half-vector sampling, PDF, cosine-weighted hemisphere sampling
- Environment map: split-sum scale/bias (Lazarov analytical fit), mip LOD from roughness, numerical BRDF LUT integration (Hammersley sequence)

### Changed — Infrastructure
- Module refactoring: wave, ray, pbr, spectral split into submodules (largest file: 2174→956 lines)
- CI/CD: GitHub Actions workflows (ci.yml, release.yml) — fmt, clippy, test (Linux/macOS), MSRV 1.89, coverage, docs, security audit, deny, semver check
- Added: SECURITY.md, CONTRIBUTING.md, CODE_OF_CONDUCT.md, deny.toml, codecov.yml
- Added: scripts/bench-history.sh (CSV tracking + benchmarks.md generation), scripts/version-bump.sh
- Makefile: added `all`, `semver` targets
- Test suite: 330 → 487 tests
- Benchmarks: 95 → 137 functions
- Performance: SPD→XYZ 80% faster (aligned fast path), Fresnel edge 15%, CRI 41%, numerous #[inline] additions
- Bug fixes: Rgb::to_u8 rounding, depth_of_field hyperfocal, shape_factor div-by-zero, conjugate_factor div-by-zero

## [0.22.3] - 2026-03-23

### Added — ray V0.2: Optical Systems
- 3D vector refraction (`refract_3d`) and 3D Snell's law with Fresnel reflectance (`snell_3d`)
- Sequential ray tracing through multiple optical surfaces (`trace_surface`, `trace_sequential`)
- Optical surface types: `SurfaceShape` (Sphere/Plane), `OpticalSurface`, `TraceRay`, `TraceHit`
- Cauchy dispersion model (`CauchyCoefficients`) with BK7 and fused silica presets
- Sellmeier dispersion model (`SellmeierCoefficients`) with 6 presets (BK7, SF11, fused silica, sapphire, water, diamond)
- Abbe number calculation from Sellmeier coefficients
- Fraunhofer spectral line constants (D, F, C)
- Prism deviation, dispersion, and angular spread functions

### Added — lens V0.2: Advanced Optics
- Thick lens equation and cardinal points (FFD, BFD, principal planes)
- F-number, aperture diameter, numerical aperture, NA from f-number
- Diffraction limit (Rayleigh criterion) and Airy disk radius
- Field of view (horizontal and diagonal)
- Diffraction-limited MTF (cutoff frequency and modulation curve)
- Seidel aberration coefficients (spherical, coma, astigmatism, field curvature, distortion)
- Shape factor and conjugate factor for lens analysis
- Longitudinal spherical aberration, chromatic aberration
- Petzval sum and Petzval radius for field curvature analysis
- Separated two-lens system (focal length, BFD)
- System magnification for multi-element systems

### Added — spectral V0.2: Color Science
- CIE 1931 2° standard observer color matching functions (81 entries, 380–780nm @ 5nm)
- `Xyz` tristimulus type with XYZ↔xyY and XYZ↔sRGB conversions
- sRGB gamma correction (linear↔gamma) with proper IEC 61966-2-1 transfer function
- Linear sRGB↔XYZ matrix conversions (D65 white point)
- Correlated color temperature from xy chromaticity (McCamy's approximation)
- CIE CMF interpolation at arbitrary wavelengths
- `Spd` spectral power distribution type with interpolation, XYZ integration, and sRGB conversion
- Blackbody SPD generator
- Standard illuminants: D65, D50, A, F2, F11
- Color Rendering Index (CRI Ra) calculation

### Fixed
- ai: replaced `anyhow` dependency with native `PrakashError`
- ai: `DaimonClient::new()` returns `Result` instead of panicking
- spectral: `wavelength_to_rgb` rejects NaN input
- spectral: `Rgb::to_u8` now rounds instead of truncating (0.999→255)
- lens: `depth_of_field` returns `f64::INFINITY` at hyperfocal distance instead of negative
- lens: `shape_factor` guards against division by zero when r1 == r2
- lens: `optical_power` and `combined_focal_length` return `Result` for zero inputs
- ray: `critical_angle` uses static error string instead of allocating on hot path
- ray: Sellmeier `n_at` guards against resonance pole division-by-zero and negative n²
- pbr: fixed operator precedence in GGX, Beckmann, and geometry functions

### Changed
- Test suite: 92 → 330 tests
- Benchmarks: 24 → 95 benchmarked functions
- Performance improvements across all modules via `#[inline]`, precomputed constants, eliminated redundant computation
- `snell_3d` delegates to `refract_3d` (single source of truth)
- Sequential ray trace sphere intersection assumes normalized direction (eliminates redundant dot product)

## [0.1.0] - 2026-03-23

### Added
- ray: 12 material refractive indices, Snell's law with TIR, Fresnel equations (s/p/unpolarized/normal), reflection (2D/3D), critical angle, Brewster's angle, Beer-Lambert attenuation
- wave: interference (constructive/destructive detection), single/double-slit diffraction, diffraction grating, thin film interference, polarization (Jones vectors), Malus's law
- spectral: wavelength→RGB (CIE 1931), Planck blackbody radiation, Wien's displacement law, color temperature→RGB, wavelength↔frequency, photon energy (J and eV), physical constants
- lens: thin lens equation, magnification, lensmaker's equation, optical power, mirrors, combined focal length, lens classification, depth of field
- pbr: Fresnel-Schlick (scalar/RGB), GGX and Beckmann NDF, Schlick-GGX geometry, Smith geometry, Cook-Torrance specular BRDF, Lambert diffuse (scalar/RGB), IOR→F0
- error: PrakashError with #[non_exhaustive], 7 variants
