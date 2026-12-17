#!/usr/bin/env bash
set -euo pipefail

########################
# Configuration
########################

# Directory where this script lives
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd -P)"

# Base dir = two levels up from unfolding/
# (i.e. .../JetsTrees, assuming the same structure)
BASE="$(cd "${SCRIPT_DIR}/../.." && pwd -P)"

# Singularity image and macro, both in the same dir as this script
SIF="${SCRIPT_DIR}/roounfold.sif"
MACRO="${SCRIPT_DIR}/unfold_data_wEff.cxx"

########################
# Arguments
########################

# 1st arg: HT data input
if [[ $# -ge 1 ]]; then
  if [[ "$1" = /* ]]; then
    INPUT_HT="$1"
  else
    INPUT_HT="${BASE}/trees/$1"
  fi
else
  INPUT_HT="${BASE}/trees/data_merged.root"
fi

# Continue to accept the optional --combined marker.
if [[ ${2:-} == --combined ]]; then
  set -- "$1" "${@:3}"
fi
if (( $# > 4 )); then
  echo "Usage: $0 [DATA [RESPONSE [OUT_DIR [NITER]]]]" >&2
  exit 2
fi
RESP_FILE="${2:-${SCRIPT_DIR}/out_embedding_BAYES/responses_embedding.root}"
OUT_DIR="${3:-${SCRIPT_DIR}/out_data}"
NITER="${4:-4}"

########################
# Checks
########################

echo "----------------------------------------"
echo "Running unfolding on REAL DATA"
echo "SCRIPT_DIR    : $SCRIPT_DIR"
echo "BASE          : $BASE"
echo "SIF           : $SIF"
echo "Macro         : $MACRO"
echo "Input HT data : $INPUT_HT"
echo "Resp. file    : $RESP_FILE"
echo "Output dir    : $OUT_DIR"
echo "Iterations    : $NITER"
echo "----------------------------------------"

[[ -f "$SIF"       ]] || { echo "ERROR: SIF not found:       $SIF";       exit 1; }
[[ -f "$MACRO"     ]] || { echo "ERROR: MACRO not found:     $MACRO";     exit 1; }
[[ -f "$INPUT_HT"  ]] || { echo "ERROR: HT input not found:  $INPUT_HT";  exit 1; }
[[ -f "$RESP_FILE" ]] || { echo "ERROR: Resp. file not found: $RESP_FILE"; exit 1; }

mkdir -p "$OUT_DIR"

# Pass physical paths to the container. On the host /gpfs01 is a symlink to
# /gpfs/mnt/gpfs01, but only the latter is bound below, so logical /gpfs01
# paths are not visible inside the container.
INPUT_HT="$(readlink -f "$INPUT_HT")"
RESP_FILE="$(readlink -f "$RESP_FILE")"
OUT_DIR="$(cd "$OUT_DIR" && pwd -P)"

########################
# Run inside container
########################

# SCRIPT_DIR/BASE resolve through the /gpfs01 symlink to the canonical
# /gpfs/mnt/gpfs01 path, so bind that exact path into the container.
apptainer exec -e -B /gpfs/mnt/gpfs01 \
  "$SIF" \
  root -l -b <<EOF
gSystem->Load("libRooUnfold");
.x ${MACRO}+("${INPUT_HT}","${RESP_FILE}","${OUT_DIR}",${NITER},"${BASE}/analysis/prescales/BHT2VPDMB-30_matched_cleaned.txt","${BASE}/analysis/prescales/VPDMB-30_matched_cleaned.txt");
.q
EOF

echo "----------------------------------------"
echo "Done."
echo "----------------------------------------"
