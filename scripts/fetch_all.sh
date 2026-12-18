#!/bin/sh
# Stage 1 downloads with a stall watchdog (DataLink calls have no timeout and hang after sleep
# or archive hiccups). Restarts the workers until every file exists or 40 passes have run.
cd "$(dirname "$0")/.." || exit 1
PY=.venv/bin/python
W='import sys; sys.path.insert(0,"scripts"); import bench_fetch as B, pandas as pd
ids=[int(s) for s in pd.read_csv(B.ROOT/"data/control_quasars.csv",dtype={"source_id":"int64"}).source_id]
B.epochs(ids=ids, rt=sys.argv[1], OUT=B.ROOT/"data"/sys.argv[2])'
count() { ls data/bench_epochs data/bench_phot data/control_epochs data/control_phot 2>/dev/null | grep -c csv; }
want=$((262*2 + 295*2)); pass=0
while [ $pass -lt 40 ]; do
  pass=$((pass+1)); pids=""
  for k in 0 1 2; do
    SHARD=$k/3 $PY -u scripts/bench_fetch.py epochs > results/logs/w_bench_$k.log 2>&1 & pids="$pids $!"
    SHARD=$k/3 $PY -u -c "$W" EPOCH_ASTROMETRY control_epochs > results/logs/w_ctrl_$k.log 2>&1 & pids="$pids $!"
  done
  $PY -u scripts/bench_fetch.py phot > results/logs/w_bench_phot.log 2>&1 & pids="$pids $!"
  $PY -u -c "$W" EPOCH_PHOTOMETRY control_phot > results/logs/w_ctrl_phot.log 2>&1 & pids="$pids $!"
  last=$(count); idle=0
  while :; do
    sleep 60; alive=0; for p in $pids; do kill -0 $p 2>/dev/null && alive=1; done
    n=$(count); if [ "$n" != "$last" ]; then last=$n; idle=0; else idle=$((idle+1)); fi
    [ $alive -eq 0 ] && break
    if [ $idle -ge 10 ]; then echo "$(date +%H:%M) pass $pass stalled; restarting"; kill $pids 2>/dev/null; break; fi
  done
  echo "$(date +%H:%M) pass $pass: $(count) of $want files"
  [ "$(count)" -ge $((want-6)) ] && [ $alive -eq 0 ] && break
  sleep 20
done
echo "bench astro $(ls data/bench_epochs | wc -l) phot $(ls data/bench_phot | wc -l); control astro $(ls data/control_epochs | wc -l) phot $(ls data/control_phot | wc -l)"
