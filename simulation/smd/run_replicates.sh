#!/usr/bin/env bash
# Run the SMD replicates for one system.
#
#   ./run_replicates.sh <construct-name> [n-replicates] [seed]
#
# Example:
#   ./run_replicates.sh hiv-1-tat-tar-1 10 0
#
# Writes directions.txt, then one configuration and one run per replicate.
#
# Ten replicates per structure with randomized directions, per the Methods.

set -euo pipefail

NAME="${1:?usage: run_replicates.sh <construct-name> [n] [seed]}"
NREP="${2:-10}"
SEED="${3:-0}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
NAMD_DIR="$HERE/../namd"
RUN="$HERE/runs/$NAME"

NAMD="${NAMD:-namd3}"
NAMD_ARGS="${NAMD_ARGS:-+p8 +devices 0}"

mkdir -p "$RUN"
cd "$RUN"

echo "==> generating $NREP pull directions (seed $SEED)"
python3 "$HERE/randomize_pull_direction.py" --n "$NREP" --seed "$SEED" \
    > directions.txt
cat directions.txt

i=0
while read -r dx dy dz; do
    i=$((i + 1))
    cfg="smd-$i.namd"
    echo "==> replicate $i/$NREP  dir=($dx, $dy, $dz)"
    sed -e "s|SYSTEM|$NAME|g" \
        -e "s|REPLICATE|$i|g" \
        -e "s|DIRX|$dx|" -e "s|DIRY|$dy|" -e "s|DIRZ|$dz|" \
        "$NAMD_DIR/smd.namd" > "$cfg"
    $NAMD $NAMD_ARGS "$cfg" > "smd-$i.log"
done < directions.txt

echo
echo "done: $NREP replicates in $RUN"
echo "next: analysis/jarzynski.py $RUN/smd-*.log"
