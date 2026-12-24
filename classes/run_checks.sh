#!/usr/bin/env bash
# Fast checks of the classification proofs (about 1 minute); run by CI on every pull request.
#   - every recorded witness of a solvable division pair, exactly (check_witnesses.py)
#   - the hand proofs of division pairs, each by its own checker script
#   - gaps.py re-proves all 86 division-free "never alone" rules and must match nd_gaps.txt
# usage: cd classes && ./run_checks.sh   (exit status 1 if any check fails)
set -u
cd "$(dirname "$0")"
PY=${PYTHON:-python3}
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
fail=0
run() {   # name, then the command; the command must exit 0
    local name=$1; shift
    local t0=$SECONDS
    if "$@" >"$tmp/$name.out" 2>&1; then
        printf 'ok    %-20s %3ds  %s\n' "$name" $((SECONDS - t0)) "$(tail -1 "$tmp/$name.out" | cut -c1-90)"
    else
        printf 'FAIL  %-20s %3ds\n' "$name" $((SECONDS - t0)); tail -20 "$tmp/$name.out"; fail=1
    fi
}
run witnesses "$PY" check_witnesses.py
for f in lemmaL_check hard51_check hard3_check hard530 hard45 hard164 hard1165 hard166 hard35 hard158 hard182 hard1118 hard1097 hard181 hard37 hard27 hard833 hard1049 hardec hard51div hard25_770 hard164_746 hard165_747 hard54_1049 hard182_1115 hard183_730; do run "$f" "$PY" "$f.py"; done
never_alone() {
    WORKER_MB=${WORKER_MB:-1000} "$PY" gaps.py nd_gaps.txt "$tmp/gaps.txt" "${WORKERS:-4}" >/dev/null || return 1
    diff <(cut -d'|' -f1,2 nd_gaps.txt | sort) <(cut -d'|' -f1,2 "$tmp/gaps.txt" | sort) || return 1
    echo "$(grep -c '^proved' "$tmp/gaps.txt") never-alone rules re-proved, same as nd_gaps.txt"
}
run never_alone never_alone
exit $fail
