#!/bin/bash
# Runs every test suite in a kernel of its own and adds up the results.
#   bash tests/run_all.sh          all suites but the long one
#   bash tests/run_all.sh long     the long one as well
# The exit code is 0 only if every suite reached its end and no check failed.
cd "$(dirname "$0")/.." || exit 2
mkdir -p tests/logs
suites="pipeline identities charged_and_regular metrics evolution_equations de_sitter rotations_and_boosts change_of_tetrad matter moving_matter force plot_geometry horizons_and_throats plots"
[ "$1" = long ] && suites="$suites kerr_symbolic_long"
passed=0; failed=0; broken=0
for s in $suites; do
  start=$(date +%s)
  wolframscript -file "tests/$s.wl" > "tests/logs/$s.out" 2>&1
  tally=$(grep -a -o -E '[0-9]+ PASS / [0-9]+ FAIL' "tests/logs/$s.out" | tail -1)
  if [ -z "$tally" ]; then        # these suites print True or False for each spacetime
    good=$(grep -a -c -E 'identities True' "tests/logs/$s.out"); bad=$(grep -a -c -E '(identities|phase4) False|-> False' "tests/logs/$s.out")
    [ "$good" -ge 4 ] && tally="$good PASS / $bad FAIL"
  fi
  if [ -z "$tally" ]; then
    printf '%-24s did not reach its end, see tests/logs/%s.out\n' "$s" "$s"; broken=$((broken+1)); continue
  fi
  p=${tally%% *}; f=${tally##*/ }; f=${f%% *}
  passed=$((passed+p)); failed=$((failed+f))
  printf '%-24s %4d passed %3d failed %5d s\n' "$s" "$p" "$f" "$(( $(date +%s) - start ))"
done
echo "total: $passed passed, $failed failed, $broken broken off"
[ $failed -eq 0 ] && [ $broken -eq 0 ]
