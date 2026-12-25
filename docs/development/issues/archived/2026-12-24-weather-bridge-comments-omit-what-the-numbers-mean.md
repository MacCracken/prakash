# `br_visibility_to_extinction` does not say which visibility it takes and calls the total extinction Mie's; `br_density_to_rayleigh_scale` does not say what it scales

**Status:** ✅ **RESOLVED in 2.16.0.** Resolution at the end of this file.
**Filed:** 2026-12-24, from badal's bridge study.
**Placement:** `src/bridge.cyr:203-211` (`br_visibility_to_extinction`) and `:177-184` (`br_density_to_rayleigh_scale`).
**Severity:** **Low.** The arithmetic is right for one reading. Another reading that the comments allow is off by 31 %,
or counts the air twice.
**Affects:** prakash 2.15.3 (and the Rust crate 1.2.0, but see the third point).

## Summary

**1. The 3.912 is ln(1/0.02), a contrast threshold of 2 %, and the comment does not say so.**

    # Visibility (km) -> Mie extinction coefficient (1/m), Koschmieder: 3.912/V_m.

The WMO defines the visibility that instruments report, the meteorological optical range, at 5 %: "the length of path in
the atmosphere required to reduce the luminous flux in a collimated beam from an incandescent lamp, at a colour
temperature of 2 700 K, to 5 % of its original value", so that the range is (1/σ)·ln(1/0.05), and σ = 2.996/V. The same
chapter gives 0.02 as Koschmieder's proposal of 1924. (WMO-No. 8, Part I, Chapter 9, §9.1; read in the preliminary 2018
edition with its changes marked,
<https://old.wmo.int/extranet/pages/prog/www/IMOP/publications/CIMO-Guide/Prelim_2018_ed/8_I_9_en_MR_tc.pdf>.)

So prakash's constant is Koschmieder's own, and right for a visibility at 2 %. For a station's or a sensor's range it
gives 31 % too much, and a caller cannot see that:

| V = 20 km | extinction | light left after 20 km |
|---|---|---|
| `br_visibility_to_extinction(20.0)` | 1.956e-4 /m | 0.0200 |
| the WMO's range, ln(20)/V | 1.498e-4 /m | 0.0500 |

**2. What a visibility gives is the whole extinction, the air's Rayleigh scattering included, not Mie's.** The beam in
the definition loses light to both. Beside prakash's own Rayleigh coefficient at 550 nm
(`atm_rayleigh_scattering_coefficient`, 1.0957e-5 /m):

| Visibility | `br_visibility_to_extinction` | of which Rayleigh |
|---|---|---|
| 20 km | 1.956e-4 /m | 6 % |
| 100 km | 3.912e-5 /m | 28 % |
| 300 km | 1.304e-5 /m | 84 % |

A caller who takes the result for the Mie part and adds the Rayleigh part, as this library's sky model adds β_R and β_M,
counts the air twice. In haze that is little; in clear air it is most of the answer.

**3. `br_density_to_rayleigh_scale` scales the coefficient at a place, and the comment has lost that word.**

    # Air density (kg/m^3) -> Rayleigh scale factor (1.0 at sea-level 1.225 kg/m^3).

Rust 1.2.0 said "Rayleigh scattering coefficient scale factor" and "scales linearly with number density". The port's
"Rayleigh scale factor" also reads as the factor for `atm_optical_depth_rayleigh`. A depth goes with the air above the
place, which is the pressure's ratio (Bodhaine et al. 1999, Eq. (25), has the molecules in the column as P·A/(mₐ·g)). At
3,000 m in the standard atmosphere the density's ratio is 0.742 and the pressure's 0.692, so the depth would come out
7 % too large.

## Suggested fix

Comments only:

```
# Air density (kg/m^3) -> the factor on the Rayleigh scattering COEFFICIENT at that place (1.0 at 1.225 kg/m^3).
# Not for an optical depth, which goes with the pressure: p / 101325.

# Visibility (km) -> extinction coefficient (1/m), Koschmieder at a contrast of 2 %: 3.912/V_m. It is the TOTAL
# extinction, Rayleigh included: for the Mie part subtract atm_rayleigh_scattering_coefficient (550 nm). A
# meteorological optical range (WMO, 5 %) is 2.996/V_m: pass 1.306 times the range.
```

A second function for the WMO's range would be a convenience, not a repair. Changing the 3.912 would break those who pass
a visibility at 2 %.

## Measure / close

The two comments name the contrast, the total and the coefficient. The values stay: `br_visibility_to_extinction(20.0)`
is 1.956e-4.

Measured on x86_64 Linux with `dist/prakash.cyr` 2.15.3 and cyrius 6.7.24. The two ratios at 3,000 m are the standard
atmosphere's formulas (288.15 K, 6.5 K/km), not prakash's. No consumer among the sibling libraries calls either function
in its source today.

## Resolution (2.16.0)

Both comments in `src/bridge.cyr` say it now: the contrast of 2 % and what to pass for a range defined at 5 %, that the
result is the total extinction and what to subtract for the Mie part, and that the density's factor is for the scattering
coefficient and not for a depth. For the Rayleigh part they name `atm_rayleigh_scattering_coefficient_corrected`, new in the
same release, because an extinction that was measured has the King factor in it; so the shares are 6 % at 20 km and 29 % at
100 km. No value moved. `tests/bridge.tcyr` pins 1.956e-4 /m at 20 km, the 2 % and the 5 % left after the path, and the
density's ratio at 3,000 m.
