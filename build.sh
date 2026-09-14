#!/bin/bash
# Build a woven puzzle ring from a weave diagram:
#
#     ./build.sh <diagram.txt>
#
# Output -> <diagram>.stl   the whole ring, bands already interlinked (print this)
#
# Each band is generated in parallel into a temporary directory, then all of
# them are concatenated into the single ring STL. The band count and every
# dimension are derived from the diagram. The knobs GAP/PUFF/FOOT (see README)
# and the PY interpreter can be overridden via the environment, e.g.
#   PUFF=0.6 ./build.sh marriage-and-engagement.txt
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="${PY:-$HERE/.venv/bin/python}"
cd "$HERE"

DIAGRAM="${1:?usage: ./build.sh <diagram.txt>}"
[ -f "$DIAGRAM" ] || { echo "no such diagram: $DIAGRAM" >&2; exit 1; }
export DIAGRAM
export GAP="${GAP:-0.3}" PUFF="${PUFF:-0.8}" FOOT="${FOOT:-0.38}"
export STAND="${STAND:-1}" STAND_DEG="${STAND_DEG:-45}"   # flat print stand on the back

NAME="$(basename "$DIAGRAM")"; NAME="${NAME%.*}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
N=$("$PY" -c "import genfull;print(genfull.NBANDS)")
echo "$NAME: $N bands (GAP=$GAP PUFF=$PUFF FOOT=$FOOT STAND=$STAND/$STAND_DEG) ..."
for i in $(seq 0 $((N-1))); do
  ( for att in 1 2 3; do "$PY" genfull.py "$i" "$TMP/ring$i.stl" && break; done ) &
done
wait
"$PY" - "$N" "$TMP" "$NAME.stl" <<'PY'
import sys, trimesh
N=int(sys.argv[1]); tmp=sys.argv[2]; out=sys.argv[3]
trimesh.util.concatenate([trimesh.load(f'{tmp}/ring{i}.stl') for i in range(N)]).export(out, file_type='stl_ascii')
print(f"wrote {out}")
PY
