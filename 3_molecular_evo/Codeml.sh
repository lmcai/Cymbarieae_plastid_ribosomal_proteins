#!/bin/bash
# Auto-tree, 2-taxon codeml runner (Bash 3 + absolute paths, no awk).
# Marks a run as SUCCESS if <N>.results.txt exists, even when codeml exits non-zero
# (e.g., "error: end of tree file." after writing results).
# Usage:
#   ./run_codeml_two_taxa_auto.sh           # all numeric *.phy
#   ./run_codeml_two_taxa_auto.sh 5 10      # only 5..10
#   CODEML_BIN="/full/path/to/codeml" ./run_codeml_two_taxa_auto.sh 5 10

set -euo pipefail

# Absolute paths to core utils (macOS)
RM="/bin/rm"; MKDIR="/bin/mkdir"; CP="/bin/cp"; LN="/bin/ln"
SORT="/usr/bin/sort"; MKTEMP="/usr/bin/mktemp"; TEE="/usr/bin/tee"
PY="${PY:-/usr/bin/python3}"        # override with: PY=/opt/homebrew/bin/python3 ...

SCRIPT_DIR="$(cd "$(dirname "$0")" >/dev/null 2>&1 && pwd)"
cd "$SCRIPT_DIR"

PHY_DIR="$SCRIPT_DIR"                              # where *.phy live
OUT_DIR="$SCRIPT_DIR/codeml_main_results"          # flat output folder
SCRATCH="$SCRIPT_DIR/.codeml_scratch"              # per-file temp dirs
CODEML_BIN="${CODEML_BIN:-codeml}"                 # set to full path if needed

# Optional numeric range
START="${1:-}"; END="${2:-}"
if [ -n "$START" ] && [ -z "$END" ]; then
  echo "Usage: $0 [START END]" >&2; exit 1
fi

# Checks
if ! command -v "$CODEML_BIN" >/dev/null 2>&1; then
  echo "ERROR: codeml not found. Set CODEML_BIN=/full/path/to/codeml or add to PATH." >&2
  exit 1
fi
if [ ! -x "$PY" ]; then
  echo "ERROR: python3 not found at $PY (override with: PY=/path/to/python3 $0)" >&2
  exit 1
fi

"$MKDIR" -p "$OUT_DIR" "$SCRATCH"

# Helper: tiny Python to read the first two taxon names from sequential PHYLIP
NAME_HELPER="$SCRATCH/get_two_names.py"
"$TEE" "$NAME_HELPER" >/dev/null <<'PY'
import sys
from pathlib import Path
p = Path(sys.argv[1])
names=[]
with p.open() as f:
    next(f, None)             # skip header "N L"
    for line in f:
        if not line.strip():  # skip blanks
            continue
        names.append(line.split()[0])
        if len(names)==2:
            break
if len(names)<2:
    sys.exit(2)
print(names[0], names[1])
PY

# Build numeric *.phy list, optionally filter by range
TMP_LIST="$("$MKTEMP" -t phylist.XXXXXX)"; trap '"/bin/rm" -f "$TMP_LIST" 2>/dev/null || true' EXIT
FOUND=0
for f in "$PHY_DIR"/*.phy; do
  [ -e "$f" ] || continue
  bn="${f##*/}"; num="${bn%.phy}"
  case "$num" in ''|*[!0-9]*) continue ;; esac
  if [ -n "$START" ] && [ -n "$END" ]; then
    [ "$num" -lt "$START" ] && continue
    [ "$num" -gt "$END" ] && continue
  fi
  printf "%s\t%s\n" "$num" "$f" >> "$TMP_LIST"
  FOUND=1
done
[ "$FOUND" -eq 1 ] || { echo "No matching numeric .phy files in $PHY_DIR"; exit 0; }

OK=0; COUNT=0

# Process in numeric order (process substitution, not a pipeline → counters persist)
while IFS=$'\t' read -r NUM PATH; do
  COUNT=$((COUNT+1))
  GENE="$NUM"
  W="$SCRATCH/$GENE"
  "$RM" -rf -- "$W"; "$MKDIR" -p "$W"

  # Read the two names via Python; split using bash built-ins (no awk)
  if ! NAMES="$("$PY" "$NAME_HELPER" "$PATH" 2>/dev/null)"; then
    echo "❌ $GENE: could not read two names from $PATH"
    continue
  fi
  N1="${NAMES%% *}"
  N2="${NAMES#* }"

  # Per-file tree that matches exactly
  printf '(%s,%s);\n' "$N1" "$N2" > "$W/tree.txt"

  # Link alignment & write per-gene control file
  "$LN" -sf "$PATH" "$W/$GENE.phy"
  "$TEE" "$W/codeml.ctl" >/dev/null <<EOF
      seqfile = $GENE.phy
      treefile = tree.txt
      outfile = ${GENE}.results.txt

        noisy = 9
      verbose = 1
      runmode = -2

      seqtype = 1
    CodonFreq = 2
        clock = 0
        model = 0
      NSsites = 0
        icode = 0
    fix_kappa = 0
        kappa = 2
    fix_omega = 0
        omega = 1
EOF

  echo "==> $GENE  (${N1},${N2})"

  # Run codeml; allow non-zero exit (e.g., "end of tree file") and judge by results presence
  ( cd "$W" && "$CODEML_BIN" codeml.ctl > run.log 2>&1 ) || true

  if [ -s "$W/${GENE}.results.txt" ]; then
    "$CP" -f "$W/${GENE}.results.txt" "$OUT_DIR/${GENE}.results.txt"
    OK=$((OK+1))
  else
    echo "❌ $GENE failed (see $W/run.log)"
  fi
done < <("$SORT" -n -k1,1 "$TMP_LIST")

echo "✅ Done. $OK of $COUNT runs produced results."
echo "Results folder: $OUT_DIR"
