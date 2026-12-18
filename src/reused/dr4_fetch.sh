#!/bin/sh
# Release-week wrapper around the download scripts (amendment 1, section B; notes/decisions.md
# 7-8 Dec 2026). The Gaia archive rejects or stalls requests when overloaded. It scores nothing.
#  1. cross-match: scripts/dr4_xmatch.py (same query as the frozen src/gaia_xmatch.py,
#     resumable, exact integer ids);
#  2. epoch download: the frozen src/gaia_epochs.py in batches of 10 (the anonymous DataLink
#     limit is 50), rerun until every matched candidate has a file. A pass that adds no file
#     for 30 minutes is killed and restarted (the DataLink client has no timeout).
# Usage: sh scripts/dr4_fetch.sh >> results/logs/dr4_fetch.log 2>&1
cd "$(dirname "$0")/.." || exit 1
PY=.venv/bin/python
$PY scripts/dr4_xmatch.py --i-confirm-prereg-is-public || { echo "cross-match NOT complete; stopping"; exit 1; }
echo "$(date) cross-match complete"
want=$(($(wc -l < data/gaia_ids.csv) - 1))
nfiles() { ls data/gaia_epochs 2>/dev/null | wc -l | tr -d ' '; }
pass=0
while [ $pass -lt 500 ]; do
  pass=$((pass + 1))
  $PY -u src/gaia_epochs.py --i-confirm-prereg-is-public --batch 10 > results/logs/epochs_pass.log 2>&1 &
  pid=$!
  last=$(nfiles); idle=0
  while kill -0 $pid 2>/dev/null; do
    sleep 60
    n=$(nfiles)
    if [ "$n" != "$last" ]; then last=$n; idle=0; else idle=$((idle + 1)); fi
    if [ $idle -ge 30 ]; then echo "$(date) pass $pass stalled for 30 min; killing"; kill $pid; fi
  done
  n=$(nfiles)
  echo "$(date) epoch pass $pass ended: $n of $want files"
  [ "$n" -ge "$want" ] && { echo "$(date) epoch download complete: $n files"; exit 0; }
  sleep 120
done
echo "epoch download NOT complete after $pass passes"; exit 1
