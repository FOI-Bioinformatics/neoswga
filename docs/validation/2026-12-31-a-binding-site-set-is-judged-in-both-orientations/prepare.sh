#!/bin/zsh
# usage: prepare.sh <label> <checkout>
# Copies counted wMel/Drosophila 12-mer tables (count-kmers output under
# params.json here) into $B1_WORK/<label>, then runs filter and
# prepare-candidates with neoswga imported from <checkout>.
set -e
B1=${B1_WORK:?set B1_WORK to a scratch directory}
PREPARED=${PREPARED:?set PREPARED to a directory holding the counted 12-mer tables}
REPO=$(cd "$(dirname "$0")/../../.." && pwd)
LABEL=$1; CHECKOUT=$2
D=$B1/$LABEL
rm -rf $D; mkdir -p $D
cp -c $PREPARED/*_12mer_all.txt $PREPARED/*_12mer_all.provenance.json $D/
python - "$D" "$(dirname "$0")/params.json" "$REPO/examples/wolbachia_pool_design/input" <<'PY'
import sys
d, template, inputs = sys.argv[1:4]
s = open(template).read().replace("@DATA@", d).replace("@INPUT@", inputs)
open(f"{d}/params.json", "w").write(s)
PY
cd $D
PYTHONPATH=$CHECKOUT python -c "import neoswga.core.filter as f; print('$LABEL module', f.__file__)"
PYTHONPATH=$CHECKOUT /usr/bin/time -l python -m neoswga.cli_unified filter -j params.json > filter.log 2>&1
PYTHONPATH=$CHECKOUT python -m neoswga.cli_unified prepare-candidates -j params.json > prepare.log 2>&1
grep -E "maximum resident|real" filter.log | tail -2
