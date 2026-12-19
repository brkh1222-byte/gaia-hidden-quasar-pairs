#!/bin/sh
# Census downloads (the 8 census sources first, then Set Q) with a stall watchdog.
# Resumable. Stops when all files exist, or after 60 passes, or when 3 passes in a row add nothing.
cd "$(dirname "$0")/.." || exit 1
PY=.venv/bin/python
W='import sys; sys.path.insert(0,"scripts"); import bench_fetch as B, pandas as pd
s=pd.read_csv(B.ROOT/"data/stage1b_sets.csv",dtype={"source_id":"int64"}); ids=[int(i) for i in pd.read_csv(B.ROOT/"data/census_list.csv",dtype={"source_id":"int64"}).source_id]+[int(i) for i in s.source_id[s.set=="Q"]]
B.epochs(ids=ids, rt=sys.argv[1], OUT=B.ROOT/"data"/sys.argv[2])'
mkdir -p data/stage1b_epochs data/stage1b_phot
count() { ls data/stage1b_epochs data/stage1b_phot | grep -c csv; }
want=616; pass=0; dry=0
while [ $pass -lt 60 ] && [ $dry -lt 3 ] && [ "$(count)" -lt $want ]; do
  pass=$((pass+1)); pids=""; start=$(count)
  for k in 0 1 2; do
    SHARD=$k/3 $PY -u -c "$W" EPOCH_ASTROMETRY stage1b_epochs > results/logs/s1b_a$k.log 2>&1 & pids="$pids $!"
  done
  SHARD=0/1 $PY -u -c "$W" EPOCH_PHOTOMETRY stage1b_phot > results/logs/s1b_p.log 2>&1 & pids="$pids $!"
  last=$start; idle=0
  while :; do
    sleep 30; alive=0; for p in $pids; do kill -0 $p 2>/dev/null && alive=1; done
    n=$(count); if [ "$n" != "$last" ]; then last=$n; idle=0; else idle=$((idle+1)); fi
    [ $alive -eq 0 ] && break
    if [ $idle -ge 12 ]; then echo "$(date +%H:%M) pass $pass stalled; restarting"; kill $pids 2>/dev/null; break; fi
  done
  [ "$(count)" -eq "$start" ] && dry=$((dry+1)) || dry=0
  echo "$(date +%H:%M) pass $pass: $(count) of $want files"; sleep 10
done
echo "DONE astrometry $(ls data/stage1b_epochs | grep -c csv) photometry $(ls data/stage1b_phot | grep -c csv)"
