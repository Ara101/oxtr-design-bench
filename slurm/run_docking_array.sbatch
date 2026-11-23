#!/bin/bash
# =============================================================================
# run_docking_array.sbatch -- replicate docking as a SLURM job array.
#
# WHY AN ARRAY. Replicate docking is embarrassingly parallel and slow: at
# exhaustiveness 8, a drug-sized ligand takes a few core-minutes and a large
# cyclic peptide can take fifteen times that. On a single node the wall time is
# fixed by the total core-hours however you divide threads and processes between
# them; splitting across N nodes is the only thing that helps.
#
# Each array element STRIDES through the task list -- element k takes lines
# k, k+N, k+2N, ... -- so slow tasks spread evenly instead of piling onto one
# element. A contiguous split would put every peptide in one block.
#
# RESUMABILITY. A task is skipped when its log already carries a rank-1 result
# row. An empty or truncated log from a preempted task is re-run rather than
# trusted, which matters on a preemptable partition: without that check a
# restart either redoes everything or silently keeps a partial result.
#
# EVERYTHING IS ENV-DRIVEN. No usernames, no absolute paths, no account names.
# Set what your cluster needs:
#
#   SCRATCH_DIR   scratch root for outputs      (default: ./out)
#   GNINA_BIN     gnina binary                  (default: gnina on PATH)
#   TASK_FILE     TSV of receptor/ligand/outdir (default: $SCRATCH_DIR/tasks.tsv)
#   BOX_FILE      JSON with center_* and size_* (default: $SCRATCH_DIR/box.json)
#   EXHAUSTIVENESS                              (default: 8)
#   WORKERS       concurrent gnina per element  (default: 4)
#   CPUS_PER_DOCK                               (default: 4)
#
#   sbatch --account=<acct> --partition=<part> --array=0-3 \
#          slurm/run_docking_array.sbatch
# =============================================================================
#SBATCH --job-name=oxtr-dock
#SBATCH --nodes=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=24G
#SBATCH --time=04:00:00
#SBATCH --output=logs/oxtr-dock_%A_%a.out
#SBATCH --error=logs/oxtr-dock_%A_%a.out

set -uo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

SCRATCH_DIR="${SCRATCH_DIR:-$PWD/out}"
GNINA_BIN="${GNINA_BIN:-gnina}"
TASK_FILE="${TASK_FILE:-$SCRATCH_DIR/tasks.tsv}"
BOX_FILE="${BOX_FILE:-$SCRATCH_DIR/box.json}"
EXHAUSTIVENESS="${EXHAUSTIVENESS:-8}"
WORKERS="${WORKERS:-4}"
CPUS_PER_DOCK="${CPUS_PER_DOCK:-4}"

NARRAY="${SLURM_ARRAY_TASK_COUNT:-1}"
ME="${SLURM_ARRAY_TASK_ID:-0}"

echo "=== $(date -u +%FT%TZ) element $ME of $NARRAY on $(hostname -s) ==="
echo "    scratch      $SCRATCH_DIR"
echo "    tasks        $TASK_FILE"
echo "    box          $BOX_FILE"
echo "    exhaustiveness $EXHAUSTIVENESS, workers $WORKERS x $CPUS_PER_DOCK cpu"

command -v "$GNINA_BIN" >/dev/null 2>&1 || [ -x "$GNINA_BIN" ] || {
    echo "ERROR: gnina not found (GNINA_BIN=$GNINA_BIN)."
    echo "       Run slurm/setup_gnina.sbatch first. No scores are produced and"
    echo "       nothing is substituted: the audit will report that docking did"
    echo "       not run."
    exit 1
}
[ -s "$TASK_FILE" ] || { echo "ERROR: no task list at $TASK_FILE"; exit 1; }
[ -s "$BOX_FILE" ]  || { echo "ERROR: no box at $BOX_FILE"; exit 1; }

# Parse the box with python rather than awk/sed: a box is JSON, and a shell
# parser that half-works is how --size_z ends up receiving "22.0\r" and gnina
# prints its usage for every task while the run still looks finished.
read -r CX CY CZ SX SY SZ < <(python - "$BOX_FILE" <<'PY'
import json, sys
b = json.load(open(sys.argv[1]))
print(b["center_x"], b["center_y"], b["center_z"],
      b["size_x"], b["size_y"], b["size_z"])
PY
) || { echo "ERROR: could not parse $BOX_FILE"; exit 1; }
echo "    box          centre ($CX, $CY, $CZ) size ${SX}x${SY}x${SZ}"

export GNINA_BIN CX CY CZ SX SY SZ EXHAUSTIVENESS CPUS_PER_DOCK

dock_one() {
    local rec="$1" lig="$2" out="$3"
    # A gnina log is only complete once it carries a rank-1 row.
    if [ -s "$out/docking.log" ] && grep -qE '^ *1  ' "$out/docking.log" 2>/dev/null; then
        return 0
    fi
    mkdir -p "$out"
    "$GNINA_BIN" -r "$rec" -l "$lig" \
        --center_x "$CX" --center_y "$CY" --center_z "$CZ" \
        --size_x "$SX" --size_y "$SY" --size_z "$SZ" \
        --exhaustiveness "$EXHAUSTIVENESS" --num_modes 9 \
        --cnn_scoring none --cpu "$CPUS_PER_DOCK" \
        --out "$out/poses.sdf.gz" > "$out/docking.log" 2>&1 \
        || echo "  FAILED: $out"
}
export -f dock_one

MINE=$(grep -v '^#' "$TASK_FILE" | awk -v me="$ME" -v n="$NARRAY" 'NR % n == me')
N_MINE=$(printf '%s\n' "$MINE" | grep -c . || true)
echo "    tasks here   $N_MINE"
[ "$N_MINE" -gt 0 ] || { echo "nothing to do for this element"; exit 0; }

printf '%s\n' "$MINE" | xargs -P "$WORKERS" -d '\n' -I{} bash -c '
    IFS=$'"'"'\t'"'"' read -r r l o <<< "{}"
    dock_one "$r" "$l" "$o"'

echo "=== $(date -u +%FT%TZ) element $ME done ==="
echo "Collect with the library API; then run:"
echo "  oxtr-bench manifest verify $SCRATCH_DIR"
