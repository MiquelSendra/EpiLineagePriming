#!/usr/bin/env bash
set -euo pipefail

echo "Checking bigWig files..."

BROKEN_DIR="data/broken_bigwigs"
mkdir -p "$BROKEN_DIR"

TOTAL=0
OK=0
FAIL=0

for f in data/Epiblast/*.bw data/Epiblast/*.bigwig \
         data/ESCells_selection/*.bw data/ESCells_selection/*.bigwig \
         data/ESC_other/*.bw data/ESC_other/*.bigwig
do
    [ -f "$f" ] || continue
    TOTAL=$((TOTAL+1))

    if python - <<PY >/dev/null 2>&1
import pyBigWig
bw = pyBigWig.open(r"""$f""")
assert bw is not None
bw.chroms()
bw.close()
PY
    then
        echo "OK   $f"
        OK=$((OK+1))
    else
        echo "FAIL $f  -> moving to $BROKEN_DIR"
        mv "$f" "$BROKEN_DIR/"
        FAIL=$((FAIL+1))
    fi
done

echo
echo "Finished scanning bigWigs"
echo "Total files:  $TOTAL"
echo "Valid files:  $OK"
echo "Broken files: $FAIL"
echo "Broken files moved to: $BROKEN_DIR"