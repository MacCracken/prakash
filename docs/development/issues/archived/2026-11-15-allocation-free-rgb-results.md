# `color_temperature_to_rgb` and `wavelength_to_rgb` allocate their result on the bump heap: 24 B per call that a caller can never free

**Status:** ✅ **RESOLVED in 2.16.0.** Resolution at the end of this file.
**Filed:** 2026-11-15, from soorat's Rust → Cyrius port, M1 part b2 (`soorat/src/color_optics.cyr`; ledger row L21 in
`soorat/docs/development/soorat-port-plan.md` §10; ADR 0002 #18).
**Placement:** `src/spectral_core.cyr`: `rgb_new` (line ~44), `color_temperature_to_rgb` (~220), `wavelength_to_rgb`
(~115), and every other function that returns a fresh `Rgb`/`RgbU8` (`rgb_clamp`, `rgb_to_u8`, …).
**Severity:** **Low.** Correctness is unaffected; the cost is unbounded heap growth for a caller that converts per
frame.
**Affects:** prakash 2.15.2 consumers on the global allocator.

## Summary

Each of these returns a pointer to a new 24-byte `Rgb` from `alloc`, the global bump allocator, which has no
individual free (only `alloc_reset`, which invalidates every pointer in the process). A consumer that calls them in
a loop grows the heap by 24 B a call for the life of the process.

soorat's `Color::from_temperature` and `Color::from_wavelength` (Rust's `optics` feature) are thin wrappers. They
read the three channels, clamp each to [0, 1] and narrow to f32, so they never need the `Rgb` after reading it.
Measured in `soorat/tests/color_optics.tcyr`:
- `SrColor_from_temperature(6500.0, c)` grows `alloc_used()` by exactly **24 B**;
- the conversions soorat can do without prakash's allocation (`from_prakash` reads a caller's `Rgb`, `to_prakash`
  writes into one) grow it by **0 B** over 1,000 round trips.

## Request

Out-pointer forms that write into an `Rgb` the caller owns (a stack `var rgb: Rgb;` or any 24 bytes), for example:

```cyrius
fn color_temperature_to_rgb_into(kelvin, out)        # writes out.r/g/b; returns out
fn wavelength_to_rgb_into(wavelength_nm, out): i64   # PK_ERR_NONE and fills out, or PK_ERR_WAVELENGTH_RANGE
```

The existing functions could become `rgb_new` plus the `_into` form, so nothing changes for current callers.
`rgb_clamp` and `rgb_to_u8` would benefit from the same pair.

## What soorat does meanwhile

It calls the allocating forms. Its docs say to call `from_temperature` and `from_wavelength` at setup, not per frame,
and the use sites carry `UPSTREAM(L21)` markers. Once `_into` forms ship, soorat calls them and its test's 24 B
becomes 0.

## A parity note

soorat's golden corpus replays 1,704 rows of Rust soorat 1.2.0's `Color` ⇄ prakash conversions against the Cyrius
side. Rust soorat calls Rust prakash 1.2.0 (glibc's `powf`/`ln` in the temperature fit); the Cyrius side calls
prakash 2.15.2. After soorat's narrowing to f32, **all 1,704 agree bit for bit**:
- 511 `color_temperature_to_rgb` inputs, every 100 K from 0 to 40,000 K, plus edges and 100 random temperatures;
- 948 `wavelength_to_rgb` inputs, every 0.5 nm from 370 to 790 nm, plus edges and 100 random wavelengths.

(`soorat/tests/golden/color_optics.tsv`; `soorat/tests/parity_optics.tcyr`.)

## Resolution (2.16.0)

Every function that returns a fresh `Rgb` or `RgbU8` for a colour it computes has a form that writes into 24 bytes of
the caller's and allocates nothing:

| Allocates | Writes into `out` |
|---|---|
| `wavelength_to_rgb(nm, err_out)` | `wavelength_to_rgb_into(nm, out)` |
| `color_temperature_to_rgb(kelvin)` | `color_temperature_to_rgb_into(kelvin, out)` |
| `rgb_clamp(c)` | `rgb_clamp_into(c, out)` |
| `rgb_to_u8(c)` | `rgb_to_u8_into(c, out)` |
| `xyz_to_linear_srgb(xyz)` | `xyz_to_linear_srgb_into(xyz, out)` |
| `xyz_to_srgb(xyz)` | `xyz_to_srgb_into(xyz, out)` |
| `spd_to_srgb(s)` | `spd_to_srgb_into(s, out)` |

- All seven return a `PK_ERR_*` code, as prakash's other out-buffer functions do, and not `out`: `PK_ERR_NONE`;
  `PK_ERR_INVALID_PARAMETER` for a null `out`, or a null colour where one goes in (a null SPD is black, as in
  `spd_to_srgb`); and from `wavelength_to_rgb_into` also `PK_ERR_WAVELENGTH_RANGE`. An error writes nothing.
- `out` may be the input.
- The functions on the left are one `alloc` in front of the same body, so their values are the same.
- `br_stellar_temperature_to_rgb(kelvin, out)`, which was there before, is the same colour as
  `color_temperature_to_rgb_into`.

`tests/spectral_core.tcyr` and `tests/spectral_cie.tcyr` measure 0 bytes of heap over the calls; the other rows hold the
values, the refusals and the call in place.
