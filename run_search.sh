#!/bin/bash
# Blind epoch-image search on a second computer (rules: notes/pair_rules.md). Usage, from the cloned folder:   bash run_search.sh
# Safe to run again after a stop: the download and the fit both resume. The search report itself runs once.
# Optional, saves hours: copy the first computer's data/pair_images folder into data/ before starting.
cd "$(dirname "$0")" || exit 1; mkdir -p results/logs data
if [ ! -x .venv/bin/python ]; then
  command -v uv >/dev/null || { echo "Install uv first, then run this again:   curl -LsSf https://astral.sh/uv/install.sh | sh"; exit 1; }
  uv venv --python 3.11 .venv && uv pip install --python .venv/bin/python -r requirements-search.txt || { echo "SETUP FAILED: send the lines above to Claude"; exit 1; }
fi
PY=".venv/bin/python -u"; KEEP=""; command -v caffeinate >/dev/null && KEEP="caffeinate -i"; P=results/pairs
say() { echo; echo "== $(date '+%d %b %H:%M')  $*"; }

if [ ! -f $P/search_summary.json ]; then
  say "Step 1 of 5: download (about 16 hours from nothing) and fit, side by side. Progress: results/logs/pair_pull_search.log and pair_fit_search.log"
  ( while true; do $KEEP $PY scripts/pair_search.py pull search >> results/logs/pair_pull_search.log 2>&1; tail -1 results/logs/pair_pull_search.log | grep -q "^DONE" && break; sleep 60; done ) &
  PULL=$!
  $KEEP $PY scripts/pair_search.py fit search >> results/logs/pair_fit_search.log 2>&1 &
  FIT=$!
  trap 'kill $PULL $FIT 2>/dev/null; pkill -f "pair_search.py (pull|fit) search"' INT TERM
  if [ ! -f $P/compare_computers.json ]; then
    until [ -f $P/parts_search/0000.csv ] || ! kill -0 $FIT 2>/dev/null; do sleep 30; done
    say "Step 2 of 5: does this computer's fit agree with the first computer's, on the first 200 sources?"
    $PY scripts/pair_search.py compare | tee results/logs/pair_compare.log
    grep -q "^AGREES" results/logs/pair_compare.log || { kill $PULL $FIT; pkill -f "pair_search.py (pull|fit) search"; rm -f $P/compare_computers.json; echo "STOPPED: the two computers disagree. Send the lines above to Claude."; exit 1; }
  fi
  say "Fitting continues. This is the long part; the computer must stay on and online."
  wait $FIT; wait $PULL
  tail -1 results/logs/pair_fit_search.log | grep -q "FIT DONE" || { echo "The fit stopped early. Run 'bash run_search.sh' again; send results/logs/pair_fit_search.log to Claude if it stops twice."; exit 1; }
  say "Step 3 of 5: the search report (runs once). These are raw counts, before the checks the rules require."
  $PY scripts/pair_search.py report search | tee results/logs/pair_report_search.log
fi
if [ ! -f $P/checks_search.csv ]; then say "Step 4 of 5: automatic checks on every flagged source"; $PY scripts/pair_checks.py search | tee results/logs/pair_checks_search.log; fi
if [ ! -f $P/injections.csv ]; then say "Step 5 of 5: completeness test (4,800 fits, a few hours)"; $KEEP $PY scripts/pair_search.py inject | tee results/logs/pair_inject.log; fi

say "Finished. Sending the results to GitHub."
FILES="$P/search.csv $P/search_flagged.csv $P/search_summary.json $P/checks_search.csv $P/injections.csv $P/injections_table.csv $P/compare_computers.json"
if git add $FILES && git commit -q -m "Blind epoch-image search: results from the second computer (fit, report, automatic checks, completeness)" && git pull -q --rebase origin main && git push -q origin main; then
  echo "PUSHED. Tell Claude on the MacBook: 'the iMac is done'."
else
  tar czf "$HOME/Desktop/pair_search_results.tar.gz" $FILES results/logs/pair_*.log 2>/dev/null
  echo "Could not push from this computer. The results are in  ~/Desktop/pair_search_results.tar.gz : send that file to the MacBook and tell Claude."
fi
