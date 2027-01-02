#!/bin/zsh
# usage: measure.sh <label> <checkout>
# Runs a default `optimize` on $B1_WORK/<label> at n = 6, 12, 24 with neoswga from
# <checkout>, then evaluates each delivered set 0 with the branch's evaluate-set.
set -e
B1=${B1_WORK:?set B1_WORK to a scratch directory}
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
PY=python
LABEL=$1; CHECKOUT=$2
for N in 6 12 24; do
  $PY -c "
import json; p=json.load(open('$B1/$LABEL/params.json')); p['num_primers']=$N; p['target_set_size']=$N
json.dump(p, open('$B1/${LABEL}_params_n$N.json','w'), indent=1)"
  rm -f $B1/${LABEL}_n$N.jsonl
  PYTHONPATH=$CHECKOUT $PY $REPO/scripts/benchmarking/time_default_optimize.py \
    $B1/$LABEL $B1/${LABEL}_params_n$N.json 1 $B1/${LABEL}_n$N.jsonl > $B1/${LABEL}_n$N.out 2>&1
  $PY -c "
import json; r=[json.loads(l) for l in open('$B1/${LABEL}_n$N.jsonl')][-1]
open('$B1/${LABEL}_n$N.txt','w').write('\n'.join(r['set0'])+'\n')"
  rm -rf $B1/eval_${LABEL}_n$N
  PYTHONPATH=$REPO $PY -m neoswga.cli_unified evaluate-set --primers-file $B1/${LABEL}_n$N.txt \
    -j $B1/${LABEL}_params_n$N.json -o $B1/eval_${LABEL}_n$N > $B1/eval_${LABEL}_n$N.log 2>&1
  echo "$LABEL n$N done"
done
