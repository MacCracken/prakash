# Prakash

> **Prakash** (Sanskrit: प्रकाश — light, illumination) — optics and light simulation for AGNOS

Physics of light: ray optics, wave optics, spectral math, lens geometry, atmospheric scattering, and physically-based rendering primitives. Written in [Cyrius](https://github.com/MacCracken/cyrius), ported from Rust (2.0.0). The 2D FFT behind `wave_pattern_fft` comes from [hisab](https://github.com/MacCracken/hisab) — `num_fft` is prakash's single hisab entry point, it ships only in the fft bundle, and the rest, complex arithmetic included, is prakash's own.

Consumed by [ranga](https://github.com/MacCracken/ranga) (spectral/colour), [tanmatra](https://github.com/MacCracken/tanmatra) (line spectra), [soorat](https://github.com/MacCracken/soorat) (colours and the BRDF LUT) and [tara](https://github.com/MacCracken/tara) (a star's colour), all four on Cyrius, each pulling `dist/prakash.cyr` as an optional git dep; upgrade notes in [docs/guides/upgrading.md](docs/guides/upgrading.md). [kiran](https://github.com/MacCracken/kiran) uses the frozen 1.x Rust crate. Details per consumer: [docs/architecture/overview.md](docs/architecture/overview.md#consumers).

## Modules

| Module | Files | Description |
|--------|-------|-------------|
| **ray** | ray_core, ray_fresnel, ray_trace, ray_prt, ray_simulate, ray_system, ray_dispersion, ray_fiber, ray_grin | Geometric optics: Snell, Fresnel (real + complex refractive index), reflection (2D/3D), critical/Brewster angle, Beer-Lambert, TIR, 12 materials. Dispersion (Sellmeier/Cauchy/Herzberger/Schott/Conrady) with analytic dn/dλ, d²n/dλ² and group index, chromatic aberration, fiber optics. **Fiber dispersion** (2.10.0): material, Gloge waveguide and total step-index D from the LP01 eigenvalue (exact within weak guidance), zero-dispersion wavelength. Sequential + recursive ray tracer with polarization, ray fans, spot diagrams, OPD, paraxial system builder, cardinal points. **GRIN ray tracing** (2.8.0): SELFOC, sech, radial/axial polynomial, Luneburg and Maxwell fish-eye profiles by Sharma's RK-Nyström, with optical path, rod and ball traces, SELFOC pitch and ABCD |
| **spectral** | spectral_core, spectral_cie, spectral_photometry, spectral_fluor, spectral_cie2006 | Wavelength↔RGB, Planck (numerically stable), Wien, color-temperature→RGB, photon energy. CIE 1931/1964/2015 observers, XYZ, SPD integration, illuminants (A/D50/D65/F2/F11, all verified against published CIE chromaticities and CCTs), **CIE 13.3 CRI** (Ra plus per-sample R_i, validated against published Ra for F2/F11/D65/A), photometry (V(λ), CIE 1951 V'(λ), luminous flux/efficacy). **Fluorescence** (2.15.0): excitation and emission spectra as `Spd`s, peaks and the Stokes shift, quantum yield (rates, comparative method), the Donaldson re-radiation matrix for spectral rendering, Förster transfer (efficiency, R₀, overlap integral). **CIE 2006 physiological observer** (2.15.2): cone fundamentals for any age 20–80 and field 1–10° from photopigment, macular and lens densities (CIE 170-1), and the CIE 2015 XYZ functions for 2° and 10° (CIE 170-2), pinned to the published tables |
| **wave** | wave_core, wave_polarization, wave_coherence, wave_airy, wave_fabry_perot, wave_diffraction, wave_doe, wave_zernike, wave_pattern, wave_pattern_fft, wave_beam, wave_focus, wave_nonlinear, wave_nim | Interference, single/double-slit + grating diffraction, thin-film reflectance, Malus, Jones/Stokes/Mueller, coherence, Airy/Bessel, Fabry-Pérot, Fraunhofer/Fresnel/Huygens diffraction, AR coatings + TMM, **absorbing multilayers** (2.10.0: complex-index TMM, R/T/A for s and p, metals and absorbing substrates), Zernike wavefronts, point-source interference patterns, 2D FFT diffraction and the PSF (`wave_pattern_fft`, fft bundle only). **Gaussian beams** (2.6.0): TEM00, q-parameter ABCD propagation, resonator eigenmodes, mode coupling, Hermite-/Laguerre-Gaussian modes, M² and ISO 11146 second moments, orbital angular momentum. **Diffractive optics** (2.9.0): grating equation, blazed/multilevel/binary/Dammann efficiencies, diffractive lens and its Abbe number, hybrid achromats, Kogelnik volume holograms. **Vectorial focusing** (2.13.0): the Richards-Wolf field near the focus of a high-NA aplanatic lens for linear, elliptical, radial and azimuthal polarization, with a uniform, Gaussian or doughnut pupil or a `GaussianBeam`; it reduces to the Airy pattern at low NA. **Nonlinear optics** (2.15.2): SHG phase mismatch, coherence length, quasi-phase-matching period and d_eff, undepleted conversion efficiency; the Kerr index, n₂ from χ⁽³⁾, B-integral, self-phase modulation, Townes and Gaussian critical powers. **Negative-index media** (2.15.2): index and impedance of a passive (ε, μ), Drude, Lorentz and split-ring responses, Snell and Fresnel for ε, μ < 0, the slab at any kx, and the Veselago-Pendry lens with its loss-limited resolution |
| **lens** | lens, lens_aberration | Thin/thick lens, lensmaker, mirrors, f-number/NA, FOV, MTF (mono/poly/through-focus), Seidel aberrations and their wavefront coefficients (W₀₄₀…W₃₁₁), aberrated OTF/MTF by pupil autocorrelation (Zernike or Seidel, sagittal/tangential, polychromatic), Petzval, depth of field, multi-element systems. **Fifth-order aberrations** (2.14.0): the Seidel and Buchdahl sums of a prescription surface by surface, twelve fifth-order coefficients in Rimmer's letters, each split into intrinsic and induced, pinned to real rays |
| **pbr** | pbr_core, pbr_advanced | Cook-Torrance, GGX/Beckmann NDF, Smith geometry, Fresnel-Schlick, Lambert; anisotropy, sheen, clearcoat, SSS, iridescence, volumetric scattering, importance sampling, split-sum IBL |
| **atmosphere** | atmosphere | Rayleigh/Mie scattering, King factor, sky color, air mass (Kasten-Young), optical depth, sunset gradient |
| **bridge** | bridge | Primitive-value cross-crate hooks: bijli (EM ↔ wavelength/index), tara (stellar temp → RGB), badal (density/humidity → scattering) |
| **serialize** | serialize | JSON roundtrips for rgb, medium, sellmeier, lens type, polarization, prescription, SPD. Emit goes straight into a `str_builder` (bayan only for round-trip-correct float rendering); parse goes through bayan's value tree |
| **ai** *(opt-in)* | ai | Daimon/Hoosh AI client — blocking HTTP POST via sandhi. **Not in the core bundle** (pulls the TLS stack); ships in `dist/prakash-ai.cyr` |
| **error** | error | `PK_ERR_*` codes + `prakash_set_log_level` / trace logging (sakshi) |

## Quick Start

```toml
# cyrius.cyml
[package]
name     = "your-project"
version  = "${file:VERSION}"
language = "cyrius"
cyrius   = "6.7.24"

[deps]
# ganita provides the transcendentals (acos/asin/atan2/pow/sinh/…) and subsumes
# matrix/linalg. math stays for comparisons/clamp/lerp/min/max + polyfills.
# This is dist/prakash.deps verbatim — the stdlib folds the core bundle needs in
# scope, on any stdlib from the cyrius 6.6.13 floor up. At the pinned 6.7.24 the
# bundle's own `# Requires` block names the nine it really needs, and
# `include "dist/prakash.cyr"` compiles on its own; on an older stdlib that block is
# short (6.6.13's bayan does not pull in syscalls or io), so declare this list.
# The JSON surface needs bayan >= 1.5.10 (cyrius >= 6.6.13).
stdlib = [
    "syscalls", "string", "alloc", "str", "fmt", "vec", "io", "args",
    "assert", "result", "math", "simd", "ganita", "tagged", "fnptr",
    "bench", "callback", "bayan", "sakshi",
]
# The ai bundle additionally needs:
#   net http tls async random fdlopen dynlib chrono sandhi

[deps.prakash]
git     = "https://github.com/MacCracken/prakash.git"
tag     = "2.16.0"
modules = ["dist/prakash.cyr"]        # math-only core (no TLS, no hisab)
# The core compiles warning-free with no hisab: everything in prakash is
# self-contained except the 2D-FFT surface (diffraction_pattern_2d,
# diffraction_pattern_circular, psf_from_wavefront, psf_diffraction_limited).
# CI proves it on every commit: scripts/check-consumer-link.sh.
#
# For that surface, pull the fft bundle instead and declare hisab yourself
# (prakash's own hisab dep is test-scoped and never reaches your resolve):
# modules = ["dist/prakash-fft.cyr"]
#   [deps.hisab]
#   git     = "https://github.com/MacCracken/hisab.git"
#   tag     = "3.6.0"                 # needs cyrius >= 6.7.23; "3.4.1" below that
#   modules = ["dist/hisab.cyr"]
#
# For the AI client instead, pull the ai bundle (adds the sandhi HTTP/TLS stack):
# modules = ["dist/prakash-ai.cyr"]
```

```cyrius
include "lib/prakash.cyr"    # the vendored bundle

alloc_init();
var err = alloc(8);          # Result<T> -> err_out pointer (PK_ERR_NONE == 0)

# Snell's law: air (n=1.0) into glass (n=1.52) at 30 degrees
var angle = f64_div(F64_PI, f64_from(6));                 # 30 deg in radians
var n_glass = f64_div(f64_from(152), f64_from(100));      # 1.52
var refracted = ray_snell(F64_ONE, n_glass, angle, err);

# Fresnel reflectance at normal incidence (~4% off glass)
var reflectance = fresnel_normal(F64_ONE, n_glass);

# 550 nm light -> sRGB (Rgb struct: Rgb_r/_g/_b accessors)
var green = wavelength_to_rgb(f64_from(550), err);

# Where does a 50 mm lens focus an object at 2 m?
var image_dist = lens_thin_image_distance(f64_from(50), f64_from(2000), err);

# Malus's law: light through a polarizer at 45 degrees (-> 50%)
var transmitted = malus_law(F64_ONE, F64_PI_4);
```

`f64` values are IEEE-754 bit patterns in `i64`; do arithmetic through `f64_add`/`f64_mul`/`f64_sqrt`/… and compare with `f64_lt`/`f64_gt` (which return `1`/`0`). `Result<T>` becomes an `err_out` pointer (check `prakash_is_ok(load64(err))`); `Option<T>` returns `1`/`0` plus an out-pointer; tuples and `[f64; N]` return through caller-supplied buffers.

A function that returns a fresh struct allocates it, and the default heap does not free ([docs/guides/allocation.md](docs/guides/allocation.md)). For a colour per frame, use the `_into` forms, which write 24 bytes of yours: `wavelength_to_rgb_into`, `color_temperature_to_rgb_into`, `rgb_clamp_into`, `rgb_to_u8_into`, `xyz_to_linear_srgb_into`, `xyz_to_srgb_into`, `spd_to_srgb_into`.

**Errors are reported, not guessed.** A function that cannot answer writes a `PK_ERR_*` code through `err_out` and returns 0, or returns NaN if it is a scalar function. It never returns a plausible-looking number. `err_out` must point to 8 writable bytes: every function writes it first. A null handle, null output buffer or null input buffer is refused rather than dereferenced.

## Three Bundles

`cyrius distlib --all` emits three self-contained bundles — a consumer links **one**:

| Bundle | Contents | Needs hisab? | Pulls TLS? |
|--------|----------|-----------|-----------|
| `dist/prakash.cyr` | all optics + serialize (math-only core) | no | no |
| `dist/prakash-fft.cyr` | the same core **plus** the 2D-FFT surface (`wave_pattern_fft`) | yes, declared by the consumer | no |
| `dist/prakash-ai.cyr` | the same core **plus** the daimon/hoosh AI client | no | yes (sandhi) |

Until 2.15.2 the core and ai bundles carried the FFT surface too, so a consumer without
hisab compiled an `undefined function 'num_fft'` warning; see
[docs/guides/upgrading.md](docs/guides/upgrading.md).

## Architecture

```
prakash (Cyrius)
  ├── hisab   (git dep, tag 3.6.0, test scope) — FFT (num_fft), fft bundle only
  ├── ganita  (stdlib) — transcendentals + linear algebra
  ├── bayan   (stdlib) — JSON (serialize module)
  ├── sakshi  (stdlib) — logging (trace diagnostics)
  └── sandhi  (stdlib) — HTTP/TLS, ai bundle only
```

## Building

```sh
cyrius deps                 # resolve the hisab git dep (test scope)
for f in tests/*.tcyr; do cyrius test "$f"; done   # 15015 assertions, 42 suites
cyrius distlib --all        # regenerate dist/prakash{,-fft,-ai}.cyr
./scripts/sync-deps-sidecar.sh   # then rewrite the dist/*.deps sidecars
cyrius bench tests/prakash.bcyr                     # 197 benchmarks
./scripts/bench-history.sh  # append to the CSV history + benchmarks.md
```

The original Rust implementation is no longer in-tree. It was retained under
`rust-old/` through 2.2.2 as the translation reference and removed in 2.2.3, once
the port-completeness review (2.2.1) had confirmed nothing was left behind. It
remains in git: `git checkout 2.2.2 -- rust-old/`, or tag `1.2.0` for the
pre-port project at the repo root. See
[docs/benchmarks-rust-v-cyrius.md](docs/benchmarks-rust-v-cyrius.md) for a
Rust-vs-Cyrius performance comparison.

## License

GPL-3.0-only — see [LICENSE](LICENSE).
