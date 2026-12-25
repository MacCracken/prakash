# `atm_optical_depth_rayleigh` and all that stands on it leave out the King factor without saying so: 4 % low at 550 nm, 7.6 % at 400 nm, and the comment claims +0.3 %

**Status:** ✅ **RESOLVED in 2.16.0.** Resolution at the end of this file.
**Filed:** 2026-12-24, from badal's bridge study.
**Placement:** `src/atmosphere.cyr`: the comment at `:38-40`; `atm_rayleigh_scattering_coefficient` (`:88`),
`atm_optical_depth_rayleigh` (`:167`) and `atm_atmospheric_transmittance` (`:179`). `docs/architecture/math.md:1032-1064`
has the same formulas and does not name the factor.
**Severity:** **Low to medium.** The error is systematic and larger than the residuals the comment states. It matters to
a caller who takes the depth as the air's; for a sky to look at it is small.
**Affects:** prakash 2.15.3 (checked), and by the changelog every version since 2.4.5.

## Summary

The scattering cross section of air carries the depolarization term F = (6 + 3ρ)/(6 − 7ρ), the King factor, about 1.05.
prakash has it (`atm_king_factor`) and a cross section with it (`atm_rayleigh_cross_section_corrected`). Nothing else
uses it: the coefficient, the depth, the transmittance and the sky colours are all without it.

That choice may be deliberate: `docs/research/physics-completeness-audit.md` §11 advised keeping the simple cross section
as the default. What is wrong is what a reader is told:

- **The comment at `:38-40`** gives the "measured residual against Hansen & Travis (1974)" as −3.1 % at 400 nm, +0.3 % at
  550 and +1.8 % at 700. Those are the residuals against Hansen & Travis *divided by 1.048*. Against the published formula
  they are −7.5 %, −4.3 % and −2.8 %. The changelog of 2.4.5 says "uncorrected" and "/ F_K" in its table, and
  `tests/atmosphere.tcyr:141-145` says it too. The source, which is what the bundle carries, does not.
- **The comments of the coefficient, the depth and the transmittance** say "at sea level", "Rayleigh optical depth
  (zenith)" and "exp(-(tau_R + tau_M) * air_mass(z))", with no word that the factor is missing. No function gives the
  depth with it.

## Reproduction

With `dist/prakash.cyr` 2.15.3, `l` in metres:

```cyrius
var t: f64 = atm_optical_depth_rayleigh(l);
var k: f64 = atm_king_factor(l);
```

| λ | `atm_optical_depth_rayleigh` | Bodhaine et al., Table 3 | Hansen & Travis | against the two | times `atm_king_factor` | against the two |
|---|---|---|---|---|---|---|
| 400 nm | 0.332894 | 0.36022 | 0.360066 | **−7.6 %, −7.5 %** | 0.349540 | −3.0 %, −2.9 % |
| 450 nm | 0.207824 | 0.22111 | 0.221292 | **−6.0 %, −6.1 %** | 0.218131 | −1.3 %, −1.4 % |
| 550 nm | 0.093131 | 0.097069 | 0.097275 | **−4.1 %, −4.3 %** | 0.097703 | +0.7 %, +0.4 % |
| 650 nm | 0.047741 | 0.049188 | 0.049323 | **−2.9 %, −3.2 %** | 0.050071 | +1.8 %, +1.5 % |
| 700 nm | 0.035494 | 0.036424 | 0.036532 | **−2.6 %, −2.8 %** | 0.037222 | +2.2 %, +1.9 % |

**Expected:** the last column's agreement, which is what the comment claims; the rest of it is the one index of
refraction for the whole band, which the comment explains.

In the transmittance, with the sun at 80° from the zenith, prakash gives 0.5163 at 550 nm and 0.1353 at 400 nm; with the
factor in the Rayleigh depth they are 0.5033 and 0.1233, so prakash lets through 2.6 % and 9.7 % more.

**Sources, opened for this:**
- Bodhaine, Wood, Dutton and Slusser (1999), *On Rayleigh Optical Depth Calculations*, J. Atmos. Oceanic Technol. 16,
  1854–1861 (<https://reef.atmos.colostate.edu/~odell/at721/resources/rayleighOpticalDepth.pdf>). Eq. (2) and the text
  after it name the term; Eq. (15) is Hansen & Travis's formula, normalized to 1013.25 mb; Table 3 has the depths at sea
  level and 45° N, 360 ppm CO₂. Its King factor at 550 nm is 1.04882.
- The original of Hansen & Travis (1974) was not reached. That its formula includes the factor is read from its agreement
  with Bodhaine's to 0.3 % at all five wavelengths.

## Suggested fix

The choice is prakash's.

1. **In any case the comments.** At `:38-40`: the residuals are against Hansen & Travis without its King factor (/ 1.048),
   and against the published depth they are −7.5 %, −4.3 % and −2.8 %. At the coefficient and the depth one line:
   "without the King factor; multiply by `atm_king_factor` for the air's own". At the transmittance: "the Rayleigh depth
   in it is without the King factor, about 1.05". The same in `math.md`.
2. **Then either** the factor beside the present functions, as the cross section has it:
   `atm_rayleigh_scattering_coefficient_corrected` and `atm_optical_depth_rayleigh_corrected`. This moves no value, but
   the transmittance and the sky functions stay as they are, or need their own.
3. **Or** the factor inside `atm_rayleigh_scattering_coefficient`, from which the depth, the transmittance and the sky
   functions all follow. Better physics with nothing to choose, but published values move by 5 % (at 2.4.5 they moved by
   12 %), and the pins in `tests/atmosphere.tcyr` for β and τ at 550 nm (`:47`, `:50`, `:145`) move with them.

## Measure / close

- The comment's figures are those of the function under it, against the source it names.
- If 2 or 3 is taken: a test holds the depth with the factor to 1 % of Bodhaine's 0.097069 at 550 nm and to 3.5 % of
  0.36022 at 400 nm.

Measured on x86_64 Linux with cyrius 6.7.24. `atm_king_factor` itself, which the changelog records as 0.12 % high, is not
the subject.

## Resolution (2.16.0)

Fixes 1 and 2 of the three above. No value that prakash gave before moves.

- **The comments.** At the prefactor, the residuals are those of the depth with the factor (−2.9 %, +0.4 %, +1.9 % at 400,
  550 and 700 nm against Hansen & Travis), and beside them those of the depth without it (−7.5 %, −4.3 %, −2.8 %). The
  module's header, the cross section, the coefficient at sea level and at altitude, the depth and the transmittance each
  say that the factor is not in them; the transmittance names what to write to have it.
- **`docs/architecture/math.md`** has the factor's formula and says which formulas are without it.
- **`atm_rayleigh_scattering_coefficient_corrected` and `atm_optical_depth_rayleigh_corrected`** are new, beside
  `atm_rayleigh_cross_section_corrected`.
- **Tests** (`tests/atmosphere.tcyr`): the corrected depth to 1 % of 0.097069 at 550 nm, to 3.5 % of 0.36022 at 400 nm and
  to 2.5 % of 0.036424 at 700 nm; the uncorrected one at its own distance from the same table; and the transmittance at
  80° with and without. That suite's note on the King factor named 1.0478 as Bodhaine's at 550 nm; it is 1.04882, and
  prakash's 1.04909 is 0.03 % high, not 0.12 %.

The transmittance and the sky colours stay without the factor. Putting it in (fix 3) would move published values by 5 %.
