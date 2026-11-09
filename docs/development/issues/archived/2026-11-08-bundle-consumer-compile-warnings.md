# A consumer of `dist/prakash.cyr` cannot compile warning-free: two raw-bit compares warn, and an unresolved `num_fft`

**Status:** ✅ **RESOLVED in 2.15.2.** Resolution at the end of this file.
**Placement:** 2.15.2.
**Discovered:** 2026-11-08, by tanmatra's port (its M6 optics profile builds against prakash 2.15.1 through an
optional `[deps.prakash]`). tanmatra's gate requires `cyrius test` to be warning-free, and only the prakash bundle's
own diagnostics break it.
**Severity:** Low. Nothing computes wrongly, but every consumer's compile carries diagnostics it can't fix without
editing its vendored `lib/prakash.cyr`, and a real warning in the consumer's own code is easy to miss among them.
**Affects:** prakash 2.15.1 (commit 1844d26), cyrius 6.7.18, the versions verified.

## Summary

| # | Diagnostic | Where | Who sees it |
|---|---|---|---|
| 1 | `comparison mixes f64 and integer operands` | `dist/prakash.cyr:9213:47`, `:9214:48` (`src/spectral_cie.cyr:3224`, `:3225`) | every consumer, and prakash's own builds |
| 2 | `undefined function 'num_fft'` | the bundle's `wave_pattern` module | every consumer that does not itself declare hisab |
| 3 | `refusing to overwrite stdlib leaf 'sakshi' -- a dependency resolves a package of the same name` | `cyrius deps` | every resolve, prakash's own included |

## 1. The two raw-bit compares in the SPD fast path

```
if (Spd_len(spd) == 81) {
    if (Spd_start_nm(spd) == f64_from(380)) {
        if (Spd_step_nm(spd) == f64_from(5)) { aligned = 1; }
    }
}
```

The comment above it explains the warning and says not to "fix" it to `f64_eq`, because this must be an exact
alignment test. That reasoning holds, but the warning doesn't have to stay. Either of these keeps the exact
comparison and compiles silently:

- **A. Compare the bit patterns as integers.** The getter is untyped, so comparing it with an integer literal is an
  integer compare: `Spd_start_nm(spd) == 0x4077C00000000000` (380.0) and `Spd_step_nm(spd) == 0x4014000000000000`
  (5.0).
- **B. Bind the getters to typed f64 locals.** `var st: f64 = Spd_start_nm(spd);` then `st == 380.0`. IEEE `==`
  against a finite, non-zero constant is true exactly when the bits are equal, so ±0 and NaN can't slip through.

Both were checked on a model of this pattern (a `#derive(accessors)` struct, cyrius 6.7.18). Only the current form
warns, and A and B agree with it on all 37 cases tried: 380.0 and its neighbours ±1 ulp, −380, 0 and NaN against each
other, plus the true match (380, 5).

## 2. `num_fft` is referenced but not shipped

`src/wave_pattern.cyr` calls hisab's `num_fft`. The bundle's `Requires` block includes `lib/bayan.cyr` but not hisab,
and `dist/prakash.deps` can't name it, since hisab is a package, not a stdlib leaf. prakash's own builds resolve it
because its manifest declares `[deps.hisab]`. A consumer that declares only `[deps.prakash]` vendors `lib/hisab.cyr`
as a transitive dependency, but nothing includes it, so the compile warns `undefined function 'num_fft'`. The
warning is harmless while `wave_pattern` is unreachable, and becomes an error once the consumer calls it.

Possible fixes, in rising order of change:
- document that a `wave_pattern` user must declare `[deps.hisab]` (silences nothing);
- add `include "lib/hisab.cyr"` to the bundle's `Requires`. It's 3.6 MB, so this costs every consumer compile time;
- move `wave_pattern` into its own profile, as `prakash-ai` already is, so the core bundle references nothing it
  doesn't ship.

## 3. sakshi is both a stdlib leaf and a package

`dist/prakash.deps` lists `sakshi` as a stdlib leaf, and prakash also depends on the sakshi package (2.5.10). Every
resolve, prakash's own included, prints:

```
warning: refusing to overwrite stdlib leaf 'sakshi' -- a dependency resolves a package of the same name.
  kept (stdlib snapshot): lib/sakshi.cyr
  skipped (dep artifact): ~/.cyrius/deps/sakshi/2.5.10/dist/sakshi.cyr
  declare it in [deps] stdlib OR depend on the package, not both.
```

The stdlib snapshot wins. Whether that is the sakshi prakash was tested against is worth confirming either way.

## Reproduction

[`repros/2026-11-08-bundle-consumer-compile-warnings.cyr`](repros/2026-11-08-bundle-consumer-compile-warnings.cyr)
is a one-call consumer of the bundle. From the prakash repo root:

```sh
cyrius build docs/development/issues/archived/repros/2026-11-08-bundle-consumer-compile-warnings.cyr /tmp/pk_consumer \
  2>&1 | grep -c "comparison mixes f64 and integer operands"   # -> 2 on 2.15.1; 0 once fixed
```

Diagnostic 2 shows in a consumer repo instead, one that declares `[deps.prakash]` but not hisab. tanmatra's
`tests/optics.tcyr` is one.

## What tanmatra does meanwhile

It accepts the three diagnostics, which are confined to the two test files that include prakash
(`tests/optics.tcyr`, `tests/optics_parity.tcyr`), and records them in its docs. Its own code and its core suite
compile warning-free.

## Resolution (2.15.2)

Measured after the repair at cyrius 6.7.18: the repro reports **0** of the compare warnings and exits 0, and
`scripts/check-consumer-link.sh` now fails the build if a consumer of `dist/prakash.cyr` sees any warning at all.

1. **The raw-bit compares.** Option A: `Spd_start_nm(spd) == 0x4077C00000000000` and
   `Spd_step_nm(spd) == 0x4014000000000000`. An untyped getter against an integer literal is the same bit compare,
   and it compiles silently. `tests/constants.tcyr` pins both literals against `f64_from(380)` and `f64_from(5)`.
   `tests/spectral_cie.tcyr` pins that the test is still exact: an SPD that is one ulp off in its start (either
   way) or its step takes the interpolating path, and the two paths give different X. Two mutants that replace
   either compare with a 1e-6 tolerance are both killed.
2. **`num_fft`.** The third option, scoped down. Only four functions call hisab:
   `diffraction_pattern_2d`, `diffraction_pattern_circular`, `psf_from_wavefront` and
   `psf_diffraction_limited`. They moved, with their scratch caches, to `src/wave_pattern_fft.cyr`, which ships
   only in a new `[lib.fft]` profile, `dist/prakash-fft.cyr`, and the rest of `wave_pattern` stays in the core.
   The core and ai bundles contain no call to `num_fft`. An add-on bundle of the one module was tried and fails
   distlib's compile-verify, which needs `error.cyr` in the same unit, so the fft bundle is whole, like ai.
3. **sakshi.** Confirmed first: the two copies are byte-identical (sha256 `8a819554…`, both sakshi 2.5.10), so
   the snapshot that wins is the sakshi prakash is tested against. The warning has two causes, and prakash
   controls one. `[deps.hisab]` is now `scope = "test"`. hisab is a dependency of prakash's suite and of the fft
   bundle's consumers, who declare it themselves, and cyrius never walks a dependency's test-scope deps. A
   consumer of prakash therefore no longer resolves hisab, its 3.6 MB, or its sakshi package, and no longer sees
   the warning on prakash's account.

   prakash's **own** resolve still prints it. Its test pass resolves hisab, whose `[deps.sakshi]` is a package,
   and the `sandhi` leaf requires the `sakshi` leaf, so dropping `sakshi` from prakash's `[deps] stdlib` changes
   nothing (measured). The remaining lever is hisab's: it could take sakshi as a stdlib leaf instead of a package.

A side effect of the test scope: distlib's compile-verify no longer has hisab in scope, so each bundle's
`# Requires` block is now the true leaf set at the pin, and `include "dist/prakash.cyr"` compiles on its own.
The published `dist/*.deps` sidecars stay the declared list (`scripts/sync-deps-sidecar.sh`), because the generated
set is the pinned snapshot's include closure and is refused at cyrius 6.6.13, the README's floor.
