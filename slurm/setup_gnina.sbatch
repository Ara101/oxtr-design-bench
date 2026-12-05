#!/bin/bash
# =============================================================================
# setup_gnina.sbatch -- fetch the GNINA static binary.
#
# GNINA is a CNN-rescored Vina fork. The release binary is self-contained, so no
# conda environment or container is needed for it.
#
# LICENCE NOT VERIFIED. GNINA's terms have not been read by anyone on this
# project. Confirm them before depending on it for anything distributed or
# published. See NOTICE_TODO.md. This script downloads a third-party binary from
# GitHub; that is a deliberate, reviewable action and not a dependency of the
# Python package.
#
# Env:
#   BIN_DIR        where to put it       (default: ./bin)
#   GNINA_VERSION  release tag           (default: v1.3)
#   GNINA_SHA256   trusted SHA-256 of the selected release binary (required)
#
#   sbatch --account=<acct> --partition=<part> slurm/setup_gnina.sbatch
#
# Or just run it on a login node: it only downloads a file.
# =============================================================================
#SBATCH --job-name=setup-gnina
#SBATCH --nodes=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=logs/setup-gnina_%j.out
#SBATCH --error=logs/setup-gnina_%j.out

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

BIN_DIR="${BIN_DIR:-$PWD/bin}"
GNINA_VERSION="${GNINA_VERSION:-v1.3}"
GNINA_BIN="$BIN_DIR/gnina"
URL="https://github.com/gnina/gnina/releases/download/${GNINA_VERSION}/gnina"

if [[ ! "${GNINA_SHA256:-}" =~ ^[[:xdigit:]]{64}$ ]]; then
    echo "Set GNINA_SHA256 to the trusted checksum for gnina $GNINA_VERSION." >&2
    exit 1
fi

verify_digest() {
    printf '%s  %s\n' "${GNINA_SHA256,,}" "$1" | sha256sum --check --status
}

mkdir -p "$BIN_DIR"

if [ -x "$GNINA_BIN" ]; then
    if ! verify_digest "$GNINA_BIN"; then
        echo "Installed GNINA checksum mismatch at $GNINA_BIN." >&2
        exit 1
    fi
    echo "gnina already present at $GNINA_BIN"
    echo "  to replace it: rm $GNINA_BIN && re-run"
else
    echo "downloading gnina $GNINA_VERSION from $URL"
    # To a temporary name first, so an interrupted download cannot leave a
    # truncated binary that looks installed and fails cryptically per task.
    tmp=$(mktemp "$BIN_DIR/gnina.partial.XXXXXX")
    trap 'rm -f -- "$tmp"' EXIT
    if command -v curl >/dev/null 2>&1; then
        curl -fL --retry 3 -o "$tmp" "$URL"
    else
        wget -q --show-progress -O "$tmp" "$URL"
    fi
    if ! verify_digest "$tmp"; then
        echo "Downloaded GNINA checksum mismatch for $GNINA_VERSION." >&2
        exit 1
    fi
    chmod +x "$tmp"
    mv "$tmp" "$GNINA_BIN"
    echo "installed $GNINA_BIN"
fi

echo
echo "verifying ..."
if "$GNINA_BIN" --version 2>&1 | head -3; then
    echo
    echo "  size: $(du -h "$GNINA_BIN" | cut -f1)"
else
    echo "WARNING: the binary downloaded but would not report a version."
    echo "         It may be incompatible with this node's glibc or CUDA. Docking"
    echo "         will report 'not run' rather than producing scores, which is"
    echo "         the intended behaviour -- but fix this before relying on it."
fi

cat <<EOF

Next:
  export GNINA_BIN="$GNINA_BIN"
  oxtr-bench backends          # confirm it is seen
  sbatch --account=<acct> --partition=<part> --array=0-3 \\
         slurm/run_docking_array.sbatch

Reminder: GNINA's licence terms are unverified. See NOTICE_TODO.md.
EOF
