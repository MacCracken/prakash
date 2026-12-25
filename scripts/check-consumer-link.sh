#!/usr/bin/env bash
# Prove the bundles link the way a CONSUMER links them: only the stdlib leaves
# each bundle's .deps sidecar names, hisab only where the bundle needs it, and no
# dependency resolution against prakash's own manifest.
#
# ⚠ WHY THIS EXISTS. ranga vendors dist/prakash.cyr and deliberately omits hisab,
# whose premultiply_alpha / linear_to_srgb collided with its own (until hisab 3.6.0
# renamed them) and which it does not need, and until 2.5.1
# nothing checked that this works: CI's examples run inside prakash's own
# manifest, so they would pass with the promise broken. This compiles
# consumer-shaped programs straight through cycc (no `cyrius build`, so no
# resolution against prakash's manifest) with explicit includes of the declared
# leaves, over the surface ranga calls and re-exports.
#
# ⭐ 2.15.2: THE CORE BUNDLE COMPILES WARNING-FREE. Through 2.15.1 it carried the
# four FFT entry points, so every hisab-free consumer compiled one `undefined
# function 'num_fft'` warning, plus two `comparison mixes f64 and integer
# operands` from the CRI fast path. A consumer whose own gate requires a clean
# compile (tanmatra's does) could not silence any of the three without editing its
# vendored copy (docs/development/issues/archived/2026-11-08-bundle-consumer-compile-warnings.md).
# The FFT surface now ships only in dist/prakash-fft.cyr, so this asserts:
#   1. the core bundle compiles with its sidecar's leaves, hisab absent, under each
#      compiler, with NO undefined function, NO warning located in the bundle and,
#      under the pinned cycc against prakash's own lib/, no warning at all;
#   2. it runs, with ranga's own pinned values (D65 CCT 6503.46 K, etc.) and the
#      Xyz field layout that ranga's tests pin with raw load64;
#   3. the bundle alone compiles too, against the pinned stdlib: its `# Requires`
#      block is now verified without hisab in scope, so `include "dist/prakash.cyr"`
#      needs nothing else at the pin (skipped with --root: the block is the pinned
#      snapshot's include closure, and 6.6.13's bayan, for one, does not pull in
#      syscalls or io the way 6.7.24's does);
#   4. the core bundle does not ship the FFT surface: calling psf_diffraction_limited
#      is refused for psf_diffraction_limited itself, and no code line in the core
#      or ai bundle names num_fft;
#   5. the fft bundle without hisab refuses to build an FFT call, for num_fft only;
#   6. the fft bundle WITH hisab, in either include order, builds and gives an Airy
#      pattern peaked at the centre (skipped with --root when DIR/lib has no hisab).
#
# Usage:  scripts/check-consumer-link.sh [--root DIR] [path/to/cycc ...]
#   --root DIR  take the stdlib leaves from DIR/lib instead of prakash's lib/,
#               compiling from DIR as that consumer would. With
#               --root ~/Repos/ranga ~/.cyrius/versions/6.6.2/bin/cycc this is
#               ranga's own toolchain and its own vendored stdlib.
#   cycc ...    further compilers to run checks 1-3 with, besides the pinned one.
# CI runs it bare: the pinned cycc, prakash's own lib/ (hisab vendored there by
# `cyrius deps`, which resolves the test-scope dep too).
set -u
cd "$(dirname "$0")/.." || exit 2
PRAKASH=$(pwd)

ROOT=$PRAKASH
if [ "${1:-}" = "--root" ]; then
    [ -n "${2:-}" ] || { echo "usage: $0 [--root DIR] [cycc ...]"; exit 2; }
    ROOT=$(cd "$2" && pwd) || exit 2
    shift 2
fi
CC=$(cyrius which) || { echo "::error::cyrius which failed"; exit 2; }
compilers=("$CC" "$@")

T=$(mktemp -d) || exit 2
trap 'rm -rf "$T"' EXIT
fail=0

leaves_of() {  # $1 = sidecar
    grep -vE '^[[:space:]]*(#|$)' "$1"
}
for sc in dist/prakash.deps dist/prakash-fft.deps; do
    for l in $(leaves_of "$sc"); do
        if [ ! -f "$ROOT/lib/$l.cyr" ]; then
            echo "::error::$sc names '$l' but $ROOT/lib/$l.cyr is missing (run cyrius deps)"
            exit 1
        fi
    done
done
if [ "$ROOT" = "$PRAKASH" ]; then
    dist='dist'
else
    dist="$PRAKASH/dist"
fi

fixture() {  # $1 = sidecar, $2 = bundle, $3 = extra statement placed before the verdict, $4 = includes before, $5 = after
    for l in $(leaves_of "$1"); do echo "include \"lib/$l.cyr\""; done
    [ -n "${4:-}" ] && echo "$4"
    echo "include \"$2\""
    [ -n "${5:-}" ] && echo "$5"
    # Helpers carry a _ccl_ prefix: Cyrius globals are last-one-wins, and the
    # bundle has its own `_r` — a fixture must not quietly replace bundle code.
    cat <<'EOF'
fn _ccl_say(s) { syscall(1, 1, s, strlen(s)); return 0; }
fn _ccl_r(a, b) { return f64_div(f64_from(a), f64_from(b)); }
fn _ccl_off(a, b, tol) { return f64_gt(f64_abs(f64_sub(a, b)), tol); }
fn main() {
    alloc_init();
    var bad = 0;
    # The surface ranga's src/spectral.cyr and tests/spectral.tcyr call.
    var w = xyz_d65_white();
    var s = f64_add(f64_add(Xyz_x(w), Xyz_y(w)), Xyz_z(w));
    var cct = cct_from_xy(f64_div(Xyz_x(w), s), f64_div(Xyz_y(w), s));
    if (_ccl_off(cct, _ccl_r(650346, 100), _ccl_r(1, 50)) == 1) { _ccl_say("D65 CCT is not 6503.46 K\n"); bad = bad + 1; }
    var w50 = xyz_d50_white();
    var s50 = f64_add(f64_add(Xyz_x(w50), Xyz_y(w50)), Xyz_z(w50));
    var cct50 = cct_from_xy(f64_div(Xyz_x(w50), s50), f64_div(Xyz_y(w50), s50));
    if (_ccl_off(cct50, _ccl_r(500212, 100), _ccl_r(1, 50)) == 1) { _ccl_say("D50 CCT is not 5002.12 K\n"); bad = bad + 1; }
    # ranga/tests/spectral.tcyr pins this layout with raw load64 at 0/8/16.
    var c = xyz_new(_ccl_r(1, 4), _ccl_r(1, 2), _ccl_r(3, 4));
    if (load64(c) != Xyz_x(c)) { _ccl_say("Xyz.x is not at offset 0\n"); bad = bad + 1; }
    if (load64(c + 8) != Xyz_y(c)) { _ccl_say("Xyz.y is not at offset 8\n"); bad = bad + 1; }
    if (load64(c + 16) != Xyz_z(c)) { _ccl_say("Xyz.z is not at offset 16\n"); bad = bad + 1; }
    if (_ccl_off(Xyz_y(cie_cmf_at(f64_from(555))), F64_ONE, _ccl_r(1, 100)) == 1) { _ccl_say("ybar(555) is not 1\n"); bad = bad + 1; }
    var bb = spd_blackbody(f64_from(6500));
    if (Spd_len(bb) != 81) { _ccl_say("blackbody SPD is not 81 samples\n"); bad = bad + 1; }
    if (f64_eq(Spd_start_nm(bb), f64_from(380)) == 0) { _ccl_say("blackbody SPD does not start at 380\n"); bad = bad + 1; }
    if (f64_eq(Spd_step_nm(bb), f64_from(5)) == 0) { _ccl_say("blackbody SPD step is not 5\n"); bad = bad + 1; }
    if (f64_eq(spec_visible_min_nm(), f64_from(380)) == 0) { _ccl_say("visible min is not 380\n"); bad = bad + 1; }
    if (f64_eq(spec_visible_max_nm(), f64_from(780)) == 0) { _ccl_say("visible max is not 780\n"); bad = bad + 1; }
    var d = spd_to_xyz(illuminant_d65());
    var ds = f64_add(f64_add(Xyz_x(d), Xyz_y(d)), Xyz_z(d));
    var dcct = cct_from_xy(f64_div(Xyz_x(d), ds), f64_div(Xyz_y(d), ds));
    if (_ccl_off(dcct, f64_from(6504), f64_from(5)) == 1) { _ccl_say("D65 SPD does not integrate to ~6504 K\n"); bad = bad + 1; }
    # The names ranga-spectral re-exports without calling (src/spectral.cyr:9-17):
    # linking them proves they exist and need nothing beyond the declared leaves.
    if (&cie_1931_table == 0) { bad = bad + 1; }
    if (&color_rendering_index == 0) { bad = bad + 1; }
    if (&color_temperature_to_rgb == 0) { bad = bad + 1; }
    if (&illuminant_a == 0) { bad = bad + 1; }
    if (&illuminant_d50 == 0) { bad = bad + 1; }
    if (&illuminant_f2 == 0) { bad = bad + 1; }
    if (&illuminant_f11 == 0) { bad = bad + 1; }
    if (&linear_to_srgb_gamma == 0) { bad = bad + 1; }
    if (&planck_radiance == 0) { bad = bad + 1; }
    if (&srgb_gamma_to_linear == 0) { bad = bad + 1; }
    if (&wavelength_to_rgb == 0) { bad = bad + 1; }
    if (&wien_peak == 0) { bad = bad + 1; }
EOF
    echo "${3:-}"
    cat <<'EOF'
    if (bad == 0) { _ccl_say("consumer surface ok\n"); }
    return bad;
}
var rc = main();
syscall(60, rc);
EOF
}

compile() {  # $1 = cycc, $2 = source, $3 = output, $4 = log; returns cycc's status
    local rc
    (cd "$ROOT" && CYRIUS_ALLOW_ABSOLUTE_INCLUDES=1 CYRIUS_NO_WARN_PIN_DRIFT=1 "$1" < "$2" > "$3" 2> "$4")
    rc=$?
    chmod +x "$3"
    return $rc
}

undefined_set() {  # distinct undefined-function names in a log, one per line
    grep -oE "undefined function '[A-Za-z0-9_]+'" "$1" | sort -u
}

# 1-2. The consumer surface on the core bundle, hisab absent, under each compiler.
fixture dist/prakash.deps "$dist/prakash.cyr" > "$T/surface.cyr"
for cc in "${compilers[@]}"; do
    if ! compile "$cc" "$T/surface.cyr" "$T/surface" "$T/surface.log"; then
        echo "::error::$cc cannot compile the core bundle with dist/prakash.deps's leaves"
        grep -iE 'error' "$T/surface.log" | head -5
        fail=1
        continue
    fi
    undef=$(undefined_set "$T/surface.log")
    if [ -n "$undef" ]; then
        echo "::error::$cc: the core bundle left functions undefined (it must reference only what it ships):"
        echo "$undef"
        fail=1
    fi
    if grep -E "^warning:[^ ]*prakash\.cyr:" "$T/surface.log"; then
        echo "::error::$cc: the core bundle's own code compiles with warnings (above)"
        fail=1
    fi
    if [ "$cc" = "$CC" ] && [ "$ROOT" = "$PRAKASH" ] && grep -qi "warning" "$T/surface.log"; then
        echo "::error::the pinned cycc compiles the core consumer with warnings:"
        grep -i "warning" "$T/surface.log" | head -5
        fail=1
    fi
    if ! out=$("$T/surface"); then
        echo "::error::$cc: the consumer surface returned wrong values without hisab:"
        echo "$out"
        fail=1
    else
        echo "$cc [$ROOT/lib]: $out (warning-free)"
    fi
done

# 3. The bundle alone, no consumer-side includes: its `# Requires` block suffices
#    at the pin. Another root brings another stdlib's include closure; skip it.
if [ "$ROOT" != "$PRAKASH" ]; then
    echo "the core bundle alone: skipped (its # Requires block is verified against the pinned stdlib)"
else
cat > "$T/alone.cyr" <<EOF
include "$dist/prakash.cyr"
fn main() {
    alloc_init();
    var err = 0;
    if (wavelength_to_rgb(f64_from(550), &err) == 0) { return 1; }
    return err;
}
var rc = main();
syscall(60, rc);
EOF
if ! compile "$CC" "$T/alone.cyr" "$T/alone" "$T/alone.log"; then
    echo "::error::include \"dist/prakash.cyr\" alone does not compile — its # Requires block is short:"
    grep -iE 'error' "$T/alone.log" | head -5
    fail=1
elif [ -n "$(undefined_set "$T/alone.log")" ] || ! "$T/alone"; then
    echo "::error::include \"dist/prakash.cyr\" alone compiled with undefined functions or failed to run:"
    undefined_set "$T/alone.log"
    fail=1
else
    echo "the core bundle alone: compiles and runs on its own # Requires block"
fi
fi

# 4. The core bundle does not ship the FFT surface, and no code in it names num_fft.
fixture dist/prakash.deps "$dist/prakash.cyr" \
    "    if (psf_diffraction_limited(16, f64_from(1)) == 0) { bad = bad + 1; }" > "$T/nofft.cyr"
if compile "$CC" "$T/nofft.cyr" "$T/nofft" "$T/nofft.log"; then
    echo "::error::calling psf_diffraction_limited against the CORE bundle BUILT — the FFT surface is still in it"
    fail=1
elif [ "$(undefined_set "$T/nofft.log")" != "undefined function 'psf_diffraction_limited'" ]; then
    echo "::error::the core bundle refused psf_diffraction_limited, but not (only) for its absence:"
    undefined_set "$T/nofft.log"
    fail=1
else
    echo "core bundle: the FFT surface is not shipped (psf_diffraction_limited is undefined)"
fi
for b in prakash.cyr prakash-ai.cyr; do
    if grep -nE '^[^#]*\bnum_fft\b' "$dist/$b"; then
        echo "::error::$dist/$b calls num_fft (above); only dist/prakash-fft.cyr may"
        fail=1
    fi
done

# 5. The fft bundle without hisab must refuse to build an FFT call, because of num_fft.
fixture dist/prakash-fft.deps "$dist/prakash-fft.cyr" \
    "    if (psf_diffraction_limited(16, f64_from(1)) == 0) { bad = bad + 1; }" > "$T/fft.cyr"
if compile "$CC" "$T/fft.cyr" "$T/fft" "$T/fft.log"; then
    echo "::error::calling psf_diffraction_limited without hisab BUILT — a call to an undefined num_fft was linked"
    fail=1
elif ! grep -q "reachable undefined" "$T/fft.log"; then
    echo "::error::the FFT-without-hisab build failed, but not for the expected reason:"
    grep -iE 'error' "$T/fft.log" | head -5
    fail=1
elif [ "$(undefined_set "$T/fft.log")" != "undefined function 'num_fft'" ]; then
    echo "::error::the FFT-without-hisab build was refused, but not (only) for num_fft:"
    undefined_set "$T/fft.log"
    fail=1
else
    echo "fft bundle without hisab: refused at build time for num_fft, as documented"
fi

# 6. The fft bundle with hisab, hisab included before and after it.
if [ ! -f "$ROOT/lib/hisab.cyr" ]; then
    echo "fft bundle with hisab: skipped ($ROOT/lib/hisab.cyr is absent)"
else
    airy='    var pk = psf_diffraction_limited(16, f64_from(3));
    if (pk == 0) { _ccl_say("psf_diffraction_limited returned 0\n"); bad = bad + 1; }
    if (pk != 0) {
        if (f64_eq(pattern2d_get(pk, 8, 8), pattern2d_max_intensity(pk)) == 0) { _ccl_say("the Airy peak is not at the centre\n"); bad = bad + 1; }
        if (f64_gt(pattern2d_get(pk, 8, 8), pattern2d_get(pk, 0, 0)) == 0) { _ccl_say("the Airy centre is not brighter than the corner\n"); bad = bad + 1; }
    }'
    for order in before after; do
        if [ $order = before ]; then
            fixture dist/prakash-fft.deps "$dist/prakash-fft.cyr" "$airy" 'include "lib/hisab.cyr"' "" > "$T/fft_$order.cyr"
        else
            fixture dist/prakash-fft.deps "$dist/prakash-fft.cyr" "$airy" "" 'include "lib/hisab.cyr"' > "$T/fft_$order.cyr"
        fi
        if ! compile "$CC" "$T/fft_$order.cyr" "$T/fft_$order" "$T/fft_$order.log"; then
            echo "::error::the fft bundle with hisab included $order it does not compile:"
            grep -iE 'error' "$T/fft_$order.log" | head -5
            fail=1
        elif [ -n "$(undefined_set "$T/fft_$order.log")" ]; then
            echo "::error::the fft bundle with hisab included $order it left functions undefined:"
            undefined_set "$T/fft_$order.log"
            fail=1
        elif ! out=$("$T/fft_$order"); then
            echo "::error::the fft bundle with hisab included $order it returned wrong values:"
            echo "$out"
            fail=1
        else
            echo "fft bundle with hisab included $order it: $out, Airy peak at the centre"
        fi
    done
fi

exit $fail
