# `color_temperature_to_rgb`'s green exponent above 6,600 K is −0.07551484937, but Tanner Helland's fit has −0.0755148492

**Status:** ✅ **RESOLVED in 2.16.0.** Resolution at the end of this file.
**Filed:** 2026-11-19, from soorat's Rust → Cyrius port, Part 0c (`soorat/src/color_optics.cyr`; ledger row L26 in
`soorat/docs/development/soorat-port-plan.md` §10; soorat ADR 0002 #36).
**Placement:** `src/spectral_core.cyr:246` (`color_temperature_to_rgb`) and its copy at `src/bridge.cyr:91`
(`br_stellar_temperature_to_rgb`): `_r(7551484937, 100000000000)`. Rust prakash 1.2.0 has the same literal,
`-0.075_514_849_37`.
**Severity:** **Low.** Above t = 66 (6,600 K), the green channel is (t − 60)^(−1.7·10⁻¹⁰) times the fit's, which
is 3–10·10⁻¹⁰ too small. That is invisible in an 8-bit colour, but it changes a correctly rounded f32 in about 1
input in 150.
**Affects:** every prakash version with the fit, through `color_temperature_to_rgb` and `br_stellar_temperature_to_rgb`.

## Summary

`color_temperature_to_rgb` documents itself as Tanner Helland's algorithm. Each of the fit's other six coefficients
matches his published value digit for digit, but the green exponent above t = 66 does not:

| | published | prakash |
|---|---|---|
| green, t > 66 | `288.1221695283 * (t - 60) ^ -0.0755148492` | `288.1221695283 * (t - 60) ^ -0.07551484937` |

prakash's value has 11 decimal places where every other coefficient has 9 or 10. It is not a longer rounding of the
same number either: −0.07551484937 rounds to −0.0755148494 at 10 places, not to −0.0755148492. So it looks like a
transcription slip.

**Sources.** tannerhelland.com refuses automated fetches, so the published value comes from two independent ports
that agree on all seven coefficients:
- the JavaScript port, which credits Helland's post:
  <https://gist.github.com/paulkaplan/5184275> (`Math.pow(green, -0.0755148492 )`);
- blucontrol's Haskell port:
  <https://hackage.haskell.org/package/blucontrol-0.4.0.0/docs/src/Blucontrol.RGB.Temperature.html>
  (`(t - 60) ** (-0.0755148492)`).

Please check the post itself before changing it.

## Measured in soorat

soorat's `Color::from_temperature` narrows prakash's channels to f32. Its corpus (ADR 0003) expects the fit's exact
value with the published coefficients, rounded once to f64 and then narrowed. With prakash's exponent, 5 of its
`from_temperature` rows give a green 1 f32 ulp off, and only the exponent causes it: with the exponent replaced,
the f32 is right on every one. Three of the 5 are recorded inputs, 13,600 K, 19,600 K and 34,700 K; the other two are
inputs near f32 midpoints. Rust soorat 1.2.0 had the same 3 rows wrong.

| kelvin | published (correct) | prakash 2.15.2 |
|---|---|---|
| 13,600 | `0x3f509157` | `0x3f509156` |
| 19,600 | `0x3f4799d8` | `0x3f4799d7` |
| 34,700 | `0x3f3ca7db` | `0x3f3ca7da` |

## Request

Use `_r(755148492, 10000000000)` at both sites. The CHANGELOG should say that green above 6,600 K moves by up to
10⁻⁹ relative, since a consumer's own golden values could change.

## What soorat does meanwhile

It calls `color_temperature_to_rgb` as it is. Its corpus keeps the 5 rows under their own name,
`Color::from_temperature_prakash`, pending in `tests/parity_features.tcyr` (`scripts/oracle/validate.py`'s
`_co_exponent_changes` names them). Once a prakash release carries the fix and soorat pins it, those rows go back to
`Color::from_temperature` and pass.

## Resolution (2.16.0)

The post itself was read, as asked (tannerhelland.com/2012/09/18/convert-temperature-rgb-algorithm-code.html). It gives
−0.0755148492 both times that it gives the exponent, and its other six coefficients are the ones prakash had. The exponent is now
that, and in one place: the two copies of the fit are one body, `_prk_temperature_rgb` in `src/error.cyr`, which
`color_temperature_to_rgb` and `br_stellar_temperature_to_rgb` call.

Green above 6,600 K moves up by 3.0 to 9.9 parts in 10¹⁰. The three temperatures of the table above give the published
column's f32, and are rows of `tests/spectral_core.tcyr`. With the old exponent 21 of that suite's assertions and 3 of
`tests/bridge.tcyr`'s fail.
