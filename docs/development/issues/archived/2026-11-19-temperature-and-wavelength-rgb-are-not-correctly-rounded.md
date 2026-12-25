# `color_temperature_to_rgb` and `wavelength_to_rgb` are not correctly rounded: up to 9 ulp (353 where blue cancels) and 2 ulp

**Status:** ✅ **RESOLVED in 2.16.0.** Resolution at the end of this file.
**Filed:** 2026-11-19, from soorat's Rust → Cyrius port, Part 0c (`soorat/src/color_optics.cyr`; ledger row L27 in
`soorat/docs/development/soorat-port-plan.md` §10; soorat ADR 0002 #36).
**Placement:** `src/spectral_core.cyr`: `wavelength_to_rgb` (line ~115) and `color_temperature_to_rgb` (~220).
**Severity:** **Low.** Each channel is within a few f64 ulps. But a consumer that narrows to f32 gets the wrong f32
wherever the exact value lies within that error of an f32 midpoint, about 1 input in 10⁸.
**Affects:** prakash 2.15.2.

## Summary

soorat's `Color::from_temperature` and `Color::from_wavelength` are prakash's `Rgb` narrowed to f32. Under soorat's
ADR 0003 their correct value is that narrowing applied to prakash's *correct* result: each channel's exact value
rounded once to f64. The exact values are:
- the fit with its published coefficients, at t = kelvin / 100 exactly;
- the piecewise-linear approximation with 0.3 and 0.7 as exact decimals.

So soorat is correct exactly where prakash's f64 is.

**Measured** by soorat's probe P15 (`soorat/scripts/probes/math/p15_prakash_rgb.tcyr` and `p15_check.py`; 20,000
seeded inputs each: kelvin in [1000, 40000), wavelength in [380, 780)). prakash's f64 against
the exact value rounded to f64, using prakash's own coefficients so that only the arithmetic is measured:

| channel | equal | worst |
|---|---|---|
| temperature red | 53% | 3 ulp |
| temperature green | 56% | 4 ulp |
| temperature blue | 89% (most inputs give the constant 0 or 1) | 9 ulp above 2,500 K, 57 at 2,000–2,500 K, **353** near its zero at ≈1,905 K: `138.52·ln(t − 10) − 305.04` cancels (1,913.79 K: blue 0.00555) |
| wavelength red | 87% | 2 ulp |
| wavelength green | 100% | 0 |
| wavelength blue | 96% | 1 ulp |

None of these random inputs gives a wrong f32, because a few ulps is about 2⁻²⁷ of an f32 ulp. But at inputs built
to sit within half an f64 ulp of an f32 midpoint, the correctly rounded f64 *is* the midpoint, so the narrowing ties
to even. prakash's f64 is 1 ulp to one side, so it narrows to the other neighbour:

| input | channel | exact − midpoint | prakash's f64 − midpoint | correct f32 | prakash narrowed |
|---|---|---|---|---|---|
| 30521.934059399704 K (`0x40ddce7bc7a11390`) | red | +0.042 ulp | +1 ulp | `0x3f1f0b3c` | `0x3f1f0b3d` |
| 400.61403131228457 nm (`0x407909d3127f4fb7`) | red | −0.142 ulp | −1 ulp | `0x3ede1286` | `0x3ede1285` |

**Where the error comes from.**
- **Wavelength:** `_r(3, 10)` and `_r(7, 10)` are rounded, and the fall-off is three roundings before the product
  rounds again. Where prakash's arithmetic is exact, it is right: a linear piece at factor 1 (one exact subtraction and
  one division), and every exact-midpoint input soorat tried on the fall-off pieces.
- **Temperature:** ganita's `pow` and `ln` (not correctly rounded, ganita's open request for a correctly rounded tier),
  plus the multiply and the divide by 255.

## Request

Correctly rounded f64 channels, or as close as is practical:
- **Wavelength** is rational, so it can be exact cheaply. Each piece is a ratio of small integers, and the fall-off
  is too: (7w − 2540)/400 below 420 nm and (5700 − 7w)/800 above 700 nm. One fused or error-free product per channel,
  then a single division, would get it correctly rounded, or within 0.5 ulp plus one rounding.
- **Temperature** needs `pow` and `ln` to better than f64. For example, a double-double evaluation with a Ziv rounding
  test, or the correctly rounded tier from ganita, once it ships. The blue channel's cancellation needs it most.

Bundle size and speed are prakash's call. soorat calls these at setup, not per frame (L21).

## What soorat does meanwhile

It calls them as they are. Its two failing inputs are corpus rows under their own names,
`Color::from_temperature_prakash` and `Color::from_wavelength_prakash`, pending in `tests/parity_features.tcyr`
(`scripts/oracle/validate.py`'s `PRAKASH_ROUNDING_PENDING`). Once prakash's results are correctly rounded there,
the rows go back to their own functions and pass.

## Resolution (2.16.0)

Both are now each channel's exact value rounded once to f64.

- **Wavelength.** Each piece is a ratio of integers in the wavelength, as this file says. The numerators are exact in f64,
  so a channel is one division. Red below 420 nm is a product of two of them, and is divided with its exact low half.
- **Temperature.** t = kelvin/100, the logarithm, the power, the constants and the division by 255 are carried in
  double-double. ganita's correctly rounded tier did ship (1.3.0), but it rounds `ln` and `pow` themselves, not this
  formula of them, and prakash's bundle has to build on older stdlibs that lack it; so the pair is in `src/error.cyr`, from
  `f64_*` arithmetic and one `f64_ln` whose error is measured and removed.
- **What is not claimed.** There is no last resort in multiprecision. The evaluation is good to about 2⁻⁹⁸ relative, so an
  exact value within some 2⁻⁴⁴ ulp of the midpoint of two doubles can round to the wrong one: one random input in about
  2⁴³. Blue crosses 0 at 1,904.496 K, and the closer it is to that, the smaller a share of it the absolute error of 2⁻⁹⁸ is
  allowed to be.

**Measured** against 70-digit decimals and exact rationals: 150,000 seeded temperatures (some 21,000 of them within 10 K of
blue's zero) and 150,000 wavelengths (half below 420 nm) give 900,000 channels, all the nearest double. The same program gives the
same bytes on aarch64 (under qemu), and with cyrius 6.6.13 and 6.7.18. The two inputs of the table above give the correct
f32, and are rows of `tests/spectral_core.tcyr`; of the rows there, 34 assertions fail on 2.15.3.

The 20,000 inputs of the first table missed the worst wavelength. Red below 420 nm was up to 3 ulp off: 3 ulp at about
one wavelength in 8,000 there, and no more than that in 10⁸ random ones. (2.15.3's f64 operations repeated outside
the library, with the same bits as the library on 20,001 wavelengths.)

A temperature costs 1.3 µs at 5,778 K and 1.7 µs at 10,000 K, from 0.15 and 0.44 µs. A wavelength costs what it did
(57 ns at 550 nm, from 67), and below 420 nm 108 ns, from 78. (Old and new body in one binary, alternating, the least of
20 runs on a busy x86_64 host.)

The third copy, `spectrum_strip`'s, had the same rounding and calls the same body now.
