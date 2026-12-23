#!/usr/bin/env bash
# The regression tests of ci/tests.tsv, as both CI pipelines run them.
#
#   ci/regression.sh fetch       astropond at ci/astropond.ref, into ./astropond
#   ci/regression.sh ids         the test ids as a JSON list
#   ci/regression.sh build       every ChaNGa build the tests need
#   ci/regression.sh run ID      the simulation, from ci/ics/<ID>
#   ci/regression.sh gate ID     analysis against ci/references; fails when it moved
#   ci/regression.sh bless ID    save the run as the new reference (then commit it)
#   ci/regression.sh ics ID      new initial conditions for a test (then run + bless it)
#
# astropond (https://github.com/robertwissing/astropond) holds the tests, their analysis
# and the ChaNGa build profiles; ci/astropond.ref is the commit used. The references are in
# ci/references/<test>/<run name>/. After a change that is meant to move results, or a new
# astropond.ref that moves a test: run + bless that ID. The initial conditions are kept
# because a glass depends on the machine and the thread count, so a reference only holds
# for the one it was made with.
#
# Environment: CHANGA_CHARM_SRC (Charm++ build), CHANGA_UTILITY_SRC (N-BodyShop utility).
set -euo pipefail
top="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
suite="$top/astropond"
tests="$top/ci/tests.tsv"
ASTROPOND_REF="$(cat "$top/ci/astropond.ref")"

export CHANGA_DIR="$top"
# The SIMD width follows -march: haswell tests the AVX2 kernels, on any runner CPU.
export CHANGA_CPU_TARGET="${CHANGA_CPU_TARGET-haswell}"
export CHANGA_CHARMRUN_OPTS="${CHANGA_CHARMRUN_OPTS:-++local +p 2}"
export EXTRANAME=ci                      # run-name tag, part of the reference names
export ASTROPOND_REFERENCES="$top/ci/references"
export ANALYSIS_REQUIRE_REFERENCE=1      # a gate without a reference fails
export GLASS_REQUIRE_CONVERGED=1
export MPLBACKEND=Agg

ids() { awk -F'\t' '!/^#/ && NF && $1 != "id" {print $1}' "$tests"; }
cell() {  # ID COLUMN
    awk -F'\t' -v id="$1" -v c="$2" '$1 == id {print ($c == "-" ? "" : $c); found=1} END {exit !found}' "$tests" ||
        { echo "no test '$1' in ci/tests.tsv" >&2; exit 1; }
}
runtest() {  # ID [runtest option]
    local id=$1 args extra; shift
    args=$(cell "$id" 2); extra=$(cell "$id" 3)
    # shellcheck disable=SC2086  # args is a word list
    ( cd "$suite" && ./runtest.sh "$@" $args 1 0 "$extra" )
}
testname() { cell "$1" 2 | awk '{print $(NF-3)}'; }
flags() { echo "$(cell "$1" 2 | awk '{NF -= 4; print}') $(cell "$1" 4)"; }   # of the analysis
datafiles() { echo "$suite/test_cases/$(testname "$1")/datafiles"; }
rundir() { cat "$suite/ci_$1.rundir"; }

case "${1:-}" in
fetch)
    git init -q "$suite"
    git -C "$suite" fetch -q --depth 1 "${ASTROPOND_URL:-https://github.com/robertwissing/astropond.git}" "$ASTROPOND_REF"
    git -C "$suite" checkout -q FETCH_HEAD
    ;;
ids)
    ids | awk '{printf "%s\"%s\"", (NR > 1 ? ", " : "["), $0} END {print "]"}'
    ;;
build)
    # A test's physics picks the build. Builds are lettered in the order of tests.tsv and
    # the letter ends the run name (...CHANGA-A), so append new tests at the end.
    for id in $(ids); do
        RUNTEST_RESOLVE_ONLY=1 runtest "$id" > "$suite/ci_$id.build.log" 2>&1 ||
            { tail -40 "$suite/ci_$id.build.log"; exit 1; }
        sed -n 's/^ChaNGa executable: //p' "$suite/ci_$id.build.log" > "$suite/ci_$id.binary"
        sed -n 's/^ChaNGa resolve-only run name: //p' "$suite/ci_$id.build.log" > "$suite/ci_$id.runname"
        echo "$id: $(cat "$suite/ci_$id.runname")  $(sed "s#$suite/##" "$suite/ci_$id.binary")"
    done
    ;;
run)
    id=$2
    mkdir -p "$(datafiles "$id")"
    cp "$top/ci/ics/$id/"* "$(datafiles "$id")/"
    echo "test_cases/$(testname "$id")/$(cat "$suite/ci_$id.runname")" > "$suite/ci_$id.rundir"
    CHANGA_BINARY="$(cat "$suite/ci_$id.binary")" runtest "$id"
    ;;
gate)
    id=$2
    cd "$suite"
    exact=$(cell "$id" 5)
    if [ -n "$exact" ]; then   # a figure for the report only: ci_exact_<exact>.png
        # shellcheck disable=SC2046
        python3 "setupfiles/IC_analysis_$(testname "$id").py" "$(rundir "$id")" $(flags "$id") \
            --save "$(rundir "$id")/exact" ${exact#* }
        cp "$(rundir "$id")/exact_${exact%% *}.png" "$(rundir "$id")/ci_exact_${exact%% *}.png"
    fi
    # shellcheck disable=SC2046
    python3 "setupfiles/IC_analysis_$(testname "$id").py" "$(rundir "$id")" $(flags "$id") \
        --reference --residual --reg-tol "$(cell "$id" 6)" --save "$(rundir "$id")/ci"
    ;;
bless)
    id=$2
    cd "$suite"
    # shellcheck disable=SC2046
    python3 "setupfiles/IC_analysis_$(testname "$id").py" "$(rundir "$id")" $(flags "$id") --save-reference
    ;;
ics)
    # The glass IC and its .param, and for MHD the .BField array ChaNGa reads.
    id=$2
    RUNTEST_IC_ONLY=1 runtest "$id"
    ic=$(ls -t "$(datafiles "$id")"/*Gk*-I.00000 | head -1); ic=${ic%.00000}
    mkdir -p "$top/ci/ics/$id"
    cp "$ic.00000" "$ic.param" "$top/ci/ics/$id/"
    [ ! -f "$ic.red" ] || cp "$ic.red" "$top/ci/ics/$id/"   # output schedule (cosmological)
    ! grep -q mhd "$suite/ci_$id.binary" || cp "$ic.00000.BField" "$top/ci/ics/$id/"
    ;;
*)
    sed -n '2,25s/^# \{0,1\}//p' "$0"; exit 64
    ;;
esac
