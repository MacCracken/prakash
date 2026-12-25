#!/usr/bin/env bash
# Rewrite dist/*.deps to state the truth for prakash's THREE bundles.
#
# WHY THIS EXISTS
# ---------------
# `cyrius distlib` writes a `dist/<lib>.deps` sidecar listing the stdlib folds a
# bundle needs in scope. It is published metadata describing the artifact.
#
# MEASURED SCOPE (re-measured at cyrius 6.5.33 for 2.2.4; do not overstate
# this): the sidecar is NOT an enforced contract. A consumer declaring fewer
# folds than it lists still resolves cleanly (exit 0), a bogus fold name in it
# raises no error, and in the git-dep flow the vendored set comes from prakash's
# own cyrius.cyml. We correct the sidecar because a published file should be
# true, not because a build breaks without it.
#
# ⛔ 2.10.1 AND 2.15.2: THE REASON THIS SCRIPT EXISTS HAS CHANGED TWICE.
# Through cyrius 6.6.17 the generator emitted `[deps] stdlib` unioned with an
# include-scan for the base bundle and a pruned inference for profiles, which was
# backwards for prakash: the base (dist/prakash.cyr, math-only) is the NARROW
# bundle. 6.6.18 threw that away. A sidecar is now whatever a compile-verify
# fixpoint proves the bundle needs, and the bundle opens with a matching
# `# Requires` include block.
#
# Through 2.15.1 that verify ran with hisab in scope, because [deps.hisab] was a
# production dep: hisab's own requires block supplied math and ganita, and its
# [deps.sakshi] supplied sakshi, so the generator derived `bayan` alone for the core,
# FALSE for a consumer without hisab. 2.15.2 made hisab `scope = "test"`, which
# distlib never sees, and the generator derives, without hisab, at cyrius 6.7.24 (the
# same leaves as at 6.7.18):
#     dist/prakash.deps      = math sakshi bayan ganita string alloc vec fnptr str
#     dist/prakash-fft.deps  = the same + result
#     dist/prakash-ai.deps   = math sakshi bayan sandhi ganita string alloc vec fnptr str fmt
# That is true AT THE PIN, and the `# Requires` block it writes now lets
# `include "dist/prakash.cyr"` compile on its own (scripts/check-consumer-link.sh,
# check 3). It is still not what this file publishes, for a reason that is new:
#
#   THE FIXPOINT IS THE PINNED SNAPSHOT'S INCLUDE CLOSURE. At 6.7.24 bayan's own
#   requires block pulls in syscalls, io, result and fmt, so the fixpoint never needs
#   to name them. A consumer on an older snapshot does: measured with
#   `scripts/check-consumer-link.sh --root ~/.cyrius/versions/6.6.13 <its cycc>`,
#   the 9 generated leaves are refused on SYS_WRITE / SYS_EXIT (bayan.cyr:708),
#   file_*, Ok and Err, and the declared list below passes, warning-free. The
#   README states a cyrius >= 6.6.13 floor for the JSON surface, so the published
#   sidecar must hold there too.
#
# So the core and fft sidecars are the declared stdlib minus the AI-only folds, and
# the ai sidecar is the full declared list. The fft bundle needs hisab as well, but
# hisab is a package, not a stdlib leaf, so no sidecar can name it: its consumers
# declare [deps.hisab] (README, Quick Start).
#
# ⚠ Two consequences of overriding it, both expected:
#   - `cyrius distlib --check` reads STALE after this script, because it compares
#     against the generated sidecar. CI runs `cyrius distlib --all`, this script
#     and `git diff dist/` instead; do the same.
#   - the `# Requires` block in each bundle names the generated leaves, which are
#     the pinned closure. At the pin the core bundle needs nothing more; on an
#     older stdlib a consumer declares this sidecar's leaves, as the README says.
#
# Upstream issue (fix shipped v6.5.10, prakash's inverted layout not covered):
#   cyrius docs/development/issues/archived/2026-08-07-distlib-deps-sidecar-under-reports.md
# setu set the precedent of a lib owning dist/ and correcting its own sidecar.
#
# USAGE
#   ./scripts/sync-deps-sidecar.sh            # rewrite the three sidecars
#   ./scripts/sync-deps-sidecar.sh --check    # exit 1 if any has drifted
#
# Run after every `cyrius distlib --all`.
set -euo pipefail

MANIFEST="cyrius.cyml"
CORE_DEPS="dist/prakash.deps"
FFT_DEPS="dist/prakash-fft.deps"
AI_DEPS="dist/prakash-ai.deps"

# Folds pulled in ONLY by src/ai.cyr's sandhi HTTP client. These are exactly what
# separates the two bundles; everything else in `[deps] stdlib` is core-safe.
# Verified against the built bundles: dist/prakash.cyr contains zero references
# to any of them (see the ai-isolation check in CI).
AI_ONLY="net http tls async random fdlopen dynlib chrono sandhi"

# Parse the `[deps] stdlib = [ ... ]` array out of the manifest, in order.
read_declared() {
    awk '
        /^stdlib[[:space:]]*=[[:space:]]*\[/ { inarr = 1 }
        inarr {
            line = $0
            while (match(line, /"[^"]+"/)) {
                item = substr(line, RSTART + 1, RLENGTH - 2)
                if (item != "stdlib") print item
                line = substr(line, RSTART + RLENGTH)
            }
            if (index($0, "]") > 0 && !/^stdlib[[:space:]]*=[[:space:]]*\[[[:space:]]*$/) inarr = 0
        }
    ' "$MANIFEST"
}

is_ai_only() {
    local fold="$1" a
    for a in $AI_ONLY; do [ "$a" = "$fold" ] && return 0; done
    return 1
}

emit() {
    # $1 = "core" | "ai" (the fft bundle is the core plus hisab, a package: "core")
    printf '# cyrius dep sidecar - stdlib leaves this fold requires in scope.\n'
    printf '# Maintained by scripts/sync-deps-sidecar.sh (NOT by `cyrius distlib` —\n'
    printf '# see that script for why prakash overrides the generated sidecar).\n'
    local fold
    while IFS= read -r fold; do
        [ -z "$fold" ] && continue
        if [ "$1" = "core" ] && is_ai_only "$fold"; then continue; fi
        printf '%s\n' "$fold"
    done < <(read_declared)
}

declared_count=$(read_declared | wc -l | tr -d ' ')
if [ "$declared_count" -lt 5 ]; then
    echo "ERROR: parsed only $declared_count stdlib folds from $MANIFEST — refusing to write." >&2
    exit 1
fi

if [ "${1:-}" = "--check" ]; then
    rc=0
    for pair in "core:$CORE_DEPS" "core:$FFT_DEPS" "ai:$AI_DEPS"; do
        profile="${pair%%:*}"; path="${pair#*:}"
        if ! diff -q <(emit "$profile") "$path" >/dev/null 2>&1; then
            echo "::error file=$path::deps sidecar drift — run ./scripts/sync-deps-sidecar.sh"
            diff <(emit "$profile") "$path" || true
            rc=1
        fi
    done
    [ $rc -eq 0 ] && echo "deps sidecars up to date (core and fft $(( declared_count - $(echo $AI_ONLY | wc -w) )) folds, ai $declared_count)"
    exit $rc
fi

emit core > "$CORE_DEPS"
emit core > "$FFT_DEPS"
emit ai   > "$AI_DEPS"
echo "wrote $CORE_DEPS ($(grep -vc '^#' "$CORE_DEPS") folds — TLS stack excluded)"
echo "wrote $FFT_DEPS ($(grep -vc '^#' "$FFT_DEPS") folds — the core's; hisab is a package, declared by the consumer)"
echo "wrote $AI_DEPS ($(grep -vc '^#' "$AI_DEPS") folds — full stack)"
