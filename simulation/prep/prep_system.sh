#!/usr/bin/env bash
# Build AMBER topology and coordinates for one system.
#
#   ./prep_system.sh <construct-name> [padding]
#
# Example:
#   ./prep_system.sh hiv-1-tat-tar-1 15
#
# Reads the ranked-0 AlphaFold model from ../../structures/predicted/<name>/,
# converts it to PDB, and runs tleap. Output lands in ./build/<name>/.
#
# Padding is 15 or 30 A per the Methods. The top-ranked AlphaFold model
# (model 0) is used.

set -euo pipefail

NAME="${1:?usage: prep_system.sh <construct-name> [padding]}"
PADDING="${2:-15}"

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SRC="$HERE/../../structures/predicted/$NAME"
OUT="$HERE/build/$NAME"

CIF="$SRC/$NAME-model-0.cif"
[ -f "$CIF" ] || { echo "no such model: $CIF" >&2; exit 1; }

mkdir -p "$OUT"

echo "==> converting $NAME model 0 to PDB"
python3 "$HERE/cif_to_pdb.py" "$CIF" "$OUT/$NAME.pdb"

echo "==> writing tleap input"
sed -e "s|@INPUT_PDB@|$OUT/$NAME.pdb|" \
    -e "s|@PADDING@|$PADDING|" \
    -e "s|@PREFIX@|$OUT/$NAME|" \
    "$HERE/tleap.in.template" > "$OUT/tleap.in"

echo "==> running tleap"
tleap -f "$OUT/tleap.in" | tee "$OUT/tleap.log"

echo "==> extracting periodic cell for NAMD"
python3 "$HERE/box_from_inpcrd.py" "$OUT/$NAME.inpcrd" > "$OUT/cell.namd"

echo
echo "built in $OUT:"
ls -1 "$OUT"
echo
echo "next: generate SMD selections if this system will be pulled"
echo "  python3 $HERE/make_smd_selections.py $OUT/$NAME.pdb $OUT"
