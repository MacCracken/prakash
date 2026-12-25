# Prakash Roadmap

> **Prakash** is the optics/light-simulation library, written in [Cyrius](https://github.com/MacCracken/cyrius). Its one external math call is hisab's FFT (`num_fft`), which ships only in the fft bundle. Consumers are listed in `docs/architecture/overview.md`.

**Forward-facing only.** This lists what is not done yet. Shipped work lives in
`CHANGELOG.md`; a finished item is deleted from here, not checked off.

## Scope

Prakash owns the **physics of light**: how light travels, bends, reflects, interferes, diffracts, polarizes, and interacts with materials. It provides the math; consumers decide what to do with it.

| Not prakash's | Owner |
|---|---|
| Rendering pipeline | kiran / soorat |
| Image processing, ICC profiles, gamut mapping | ranga |
| Vectors, geometry, calculus, FFT | hisab (prakash calls only `num_fft`) |
| 3D scene graph | kiran |

## Release plan

Each open item is pinned to the minor release that ships it, in build order. Fixes found along
the way ship as patches of the current minor.

**No release is pinned.** 2.15.2 shipped the last three rows (nonlinear optics, negative-index
media, the CIE 2006 observer; see `CHANGELOG.md`). The next item is added here with the release
that carries it and what it is pinned against.

## Constraints — read before optimizing or testing

Each of these rules is a measurement. The CHANGELOG has the story behind each one.

**Performance**
- **Cost model** (cyrius 6.7.18, on a quiet host; side by side on a busy one, 6.7.24 is no
  slower on any row, and sin, cos and pow take about half the time):
  - `f64_mul` (~2 ns) and `f64_div` (~4.5 ns) are inline; a user-function call adds
    1–3 ns.
  - The expensive calls are transcendentals: ln ~43 ns, atan2 ~53 ns, exp ~20 ns,
    sin/cos ~45 ns, pow ~198 ns.
  - ⚠ sin/cos cost ~525 ns at |x| ≥ 2^20·π/2 ≈ 1.65e6 (full reduction). A phase from a
    path goes through `_prk_cycles_phase(r/λ)`, not k·r: a path of 0.14 m at 550 nm
    crosses that line, and the reduced form also rounds less.
  - So remove transcendental and function calls, not arithmetic, and hoist
    loop-invariant transcendentals first.
- **Benchmarking:** run-to-run spread reaches 40%. Prove any change same-binary,
  with both copies in one bench binary plus an A/A pair.
- **Numerically stable rewrites:** the first stable form is not always the cheapest
  one. Benchmark the alternatives.
- **Hand-inlining:** only at measurably hot sites. A constant helper returns a
  literal, pinned bit for bit in `tests/constants.tcyr`.
- **Small allocations:** fixed-size scratch `alloc(16)` costs ~7 ns. It is worth
  converting only on rows of a few hundred ns.
- **Caller buffers:** a caller buffer needs a caller that owns the lifetime.
  `trace_sequential` retains its hits.
- **Dead ends:**
  - SIMD is exhausted: only raw `f64v_*` bulk calls help. Below cyrius 6.7.19 they
    round an odd count up and write past the end, so the bundle hands them even counts
    for as long as its floor is older than that (`pattern2d_normalized`).
  - `hvec3_*` in internals costs 2–11%.
  - hisab's quadrature fits no prakash path.
- **JSON cost:** the encoders write a name with `str_builder_add_json_str`, which escapes
  byte-identically to bayan's builder. For an 11-byte name it is the cheaper of the two (318
  against 375 ns at 6.7.24, no value tree to allocate). For a long string it no longer is:
  from cyrius 6.7.19 bayan appends a run of plain bytes at once, 9.6 µs for 4 KiB against 75.

**Data and API**
- **`SellmeierCoefficients`** holds three terms. Measure a least-squares merge
  before widening it; water's four-term fit merges to 3.5e-6 in n.
- **An `Spd`** holds point samples, not bin integrals. Integrating while building
  one makes photometry 5× wrong while chromaticity still looks right.
- **CIE 2006 normalization:** from 1-nm data the cone peaks reach the TC 1-97
  calculator's 0.1-nm normalization to 6.4e-6 (L), 3.4e-5 (S) and 8.0e-5 (M,
  energy, at 6.75 deg and 80: a sub-nanometre second peak), and no interpolation
  of the inputs does better (measured). Closer needs the 0.1-nm data, 44,000
  values. The standard observers are the published tables instead.

**Testing**
- **Pin against an independent implementation or reference**, never a value derived
  from the code. A shape or ratio check cannot see a constant factor.
- **Pin relationships:**
  - a derived constant against its derivation;
  - two functions naming one quantity against each other;
  - two models of one material at their true agreement.
- **Every Sellmeier preset** carries an Abbe pin. A fidelity repair below the
  physics tolerance needs a pin on the literal.
- **Before repairing a formula,** grep for its other evaluation sites.
- **Distributions:** the integral is the strongest check. Range assertions
  supplement value pins; they never replace them.
- **Numeric windows and tolerances:** measure them across the whole domain,
  including both edges.
- **Sample non-dyadic inputs.** A dyadic argument (k/4) is exact where a general
  one rounds: 2.15.2's perfect lens passed every kx = k/4 and failed one random
  kx in 27.
- **Defect classes** (null handles, zero counts) are swept mechanically, one build
  per public function, not by reading.
- **Upstream defects** are pinned at their defective value, so the assertion fails
  when upstream fixes them. Example: `f64v_scale` past an odd count, repaired in cyrius
  6.7.19, turned `tests/simd.tcyr` red at the move to 6.7.24.
- **Counts and measurements in prose drift:** re-measure them whenever a release
  touches the code or the tests.
- **Test the source, not the bundle.** Bundle inclusion only answers "does it link"
  (`tests/ai_bundle.tcyr`).
