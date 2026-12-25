# Allocation and memory in prakash

> **prakash never frees.** Every byte a call allocates is held for the life of the
> process. This page says what each entry point costs so a consumer can size its
> own usage, and what the reclaim options are.

## The allocator

prakash allocates through the Cyrius stdlib's bump allocator (`lib/alloc.cyr`):
a pointer walks forward through mmap'd chunks, and `free` does not exist. There
is no garbage collector and no reference counting.

⚠ **`alloc()` does not take a lock in a single-threaded process.**
`_alloc_lock_acquire` returns immediately while `_threads_active == 0`, and
prakash never spawns a thread. That flag is process-wide, so a *consumer* that
spawns one arms the lock for every subsequent allocation.

## Per-call cost of the public entry points

Measured on x86-64 with `alloc_used()` deltas, steady state (caches warm). Every row
of both tables was measured again at 2.16.0. "Retained" is the part you keep — the returned
object. "Scratch" was working memory; since 2.3.8 the 2D diffraction path reuses it.

| Entry point | Bytes per call | Note |
|---|---:|---|
| `trace_surface` (hit) | 128 | 80 on TIR; **0** on a miss or aperture reject |
| `trace_sequential` (2 surfaces) | 408 | 2 × `trace_surface` + the vec |
| `spot_diagram` (3 × 6 fan) | 11,304 | 38 × `trace_surface` |
| `diffraction_pattern_2d(64×64)` | 32,792 | was 99,352 before 2.3.8 |
| `diffraction_pattern_circular(32)` | 8,216 | was 33,304 |
| `psf_from_wavefront(32×32)` | 8,216 | was 25,112 |
| `pbr_integrate_brdf_lut` | 0 | since 2.3.7 |
| `wavelength_to_rgb`, `color_temperature_to_rgb`, `rgb_clamp`, `rgb_to_u8`, `xyz_to_linear_srgb`, `xyz_to_srgb`, `spd_to_srgb` | 24 | the returned `Rgb` or `RgbU8`. **0** in the `_into` form of each (2.16.0), which writes into 24 bytes of yours |
| `multilayer_rt` | 48 | 80 before 2.3.7 |

**Formulas for the pattern functions**, exact at every size measured:

```
diffraction_pattern_2d(n, n)      = 8n² + 24     retained
diffraction_pattern_circular(n)   = 8n² + 24     retained
```

⚠ **The returned `Pattern2D` is the floor and it is never reclaimed.** A
256-sample PSF sweep at 64×64 retains about 8.4 MB no matter what the scratch
does. Size for the retained figure, not the per-call one.

### JSON

An encoder allocates a string builder, a buffer once the text passes 64 bytes, and the text. What it
costs grows with the text: with the number of samples or surfaces, the length of a name **and the decimal
length of each value**. The builder is the stdlib's, so the figures depend on the cyrius **you** compile
with. From 6.7.21 the buffer grows in place on the heap; before that, every smaller buffer was left behind.

| Entry point | cyrius 6.7.18 to 6.7.20 | 6.7.21 to 6.7.24 |
|---|---:|---:|
| `rgb_to_json`, (0.25, 0.5, 0.75) | 136 | 144 |
| `rgb_to_json`, (1/3, 2/3, 1/7) | 304 | 312 |
| `medium_to_json`, air or glass | 152 | 160 |
| `medium_to_json`, crown glass | 160 | 168 |
| `sellmeier_to_json`, BK7 | 336 | 344 |
| `prescription_to_json`, 6 surfaces | 1,488 | 1,112 |
| `spd_to_json`, F2 (81 samples) | 1,464 | 1,088 |
| `spd_to_json`, D65 | 2,576 | 1,688 |
| `spd_to_json`, illuminant A | 5,616 | 3,704 |
| `spd_to_json`, blackbody at 5,000 K | 5,632 | 3,720 |

Size for the longest text you write: a computed channel or sample usually has 16 or 17 digits. From 6.7.21
a text of L bytes costs 112, plus L + 1 rounded up to a multiple of 8, plus the buffer when L is over 64:
128 bytes, doubled until it holds the text. The two encoders that write a name, `medium_to_json` and
`prescription_to_json`, cost 16 more. They write the name in one piece, so a long one changes where the buffer
starts: when the text up to the name's closing quote is over 128 bytes, at that length plus 64. That is doubled in
the same way, and the buffer is rounded up to a multiple of 8. A medium whose text is 240 bytes long costs 680.
Every row above is that sum, and so were 12,020 documents with names of 0 to 600 bytes. The sum is never more
than 3 L + 140.

In an [allocation scope](#3-an-allocation-scope-from-cyrius-6719) the buffer does not grow in place, and what it
outgrew stays in the arena until the reset: D65 takes 2,584 bytes there, and the blackbody 5,640.

## Reclaiming memory

There are three options. In the second and the third, **`prakash_reset_caches()` is not optional**.

### 1. Process lifetime

The intended model. Load, compute, exit. No action needed.

### 2. `alloc_reset()` — and you MUST follow it with `prakash_reset_caches()`

⛔ **Calling the stdlib's `alloc_reset()` without `prakash_reset_caches()`
silently corrupts every colour value prakash produces.** prakash memoises 21
tables — the CIE observers, the standard illuminants, the CRI test-colour
samples, the photopic and scotopic V(λ) curves — as pointers into the heap that
`alloc_reset()` scrubs. The pointers survive; the data does not.

Measured before the fix: `cie_cmf_at(555)` returned ȳ = **1.0** before a reset
and **0.0** after. 555 nm is the photopic peak, which is 1.0 by definition, so
`spd_to_xyz`, `luminous_flux` and the whole CRI computation silently produced
garbage. No error was reported and nothing crashed.

```cyrius
alloc_reset();
var _r = prakash_reset_caches();   # ⛔ not optional
```

`prakash_reset_caches()` is a *forget*, not a free: it drops the memo pointers so
the next call rebuilds each table from the compiled-in constants. Rebuilding all
21 costs about 24 KB.

⛔ **Before 2.5.1 it did not cover the 2D-diffraction scratch blocks**, which
2.3.8 added one release after it. With the recipe above followed exactly, the next
`diffraction_pattern_circular(64, 10)` wrote into memory the allocator had already
handed back out: **12,416 of a fresh 16,384-word buffer overwritten**, and the
pattern itself wrong. Those six pointers live in `wave_pattern_fft` (in `wave_pattern`
until 2.15.2), which comes after the reset in the bundle, so since 2.5.1 the reset bumps an epoch and they drop
themselves on their next use. Pinned in `tests/hardening.tcyr`.

### 3. An allocation scope, from cyrius 6.7.19

`alloc_push` sends every `alloc()`, prakash's included, to an arena of yours until `alloc_pop`. Give the
arena back after each step, and the rest of your heap is untouched:

```cyrius
var step = arena_allocator_growable(65536);   # once

var _p = alloc_push(step);
# ... prakash calls; copy out what you keep
_p = alloc_pop();
var _r = prakash_reset_caches();   # ⛔ not optional: a table first used in the step lies in the arena
_p = reset_via(step);
```

Every handle made in the scope dies with `reset_via`. Tables and scratch are built again in the next step.
`alloc_push` answers -1 and routes nothing once the process has started a thread, so check it. Pinned in
`tests/hardening.tcyr`: after the first step, which sizes the arena, three more take nothing from the heap.

## Thread safety

prakash makes **no thread-safety guarantee**, and two things narrow it further:

- The **2D diffraction path** (`diffraction_pattern_2d`,
  `diffraction_pattern_circular`, `psf_from_wavefront`,
  `psf_diffraction_limited`) uses module-scope scratch caches since 2.3.8.
  Concurrent calls into it will corrupt each other. Serialise them.
- The 21 memoised tables are built lazily. Two threads racing the first call
  build identical bytes, so that race is benign — but `prakash_reset_caches()`
  during a concurrent call is not.

Everything else allocates per call and holds no shared state.

## If you are running out of memory

1. Are you retaining `Pattern2D` results you no longer need? That is the floor,
   and no prakash change can lower it.
2. Can you restructure as compute-then-exit? That is the model prakash is for.
3. If neither, put each step in an allocation scope, or call `alloc_reset()` +
   `prakash_reset_caches()` between epochs, which invalidates every handle you
   still hold.
