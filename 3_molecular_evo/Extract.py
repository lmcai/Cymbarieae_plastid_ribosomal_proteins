#!/usr/bin/env python3
import re, csv, sys
from pathlib import Path
import argparse

ap = argparse.ArgumentParser(description="Extract dN, dS, omega from codeml results.")
ap.add_argument("--in-dir", default="codeml_main_results", help="Folder with results")
ap.add_argument("--glob", default="*.results.txt", help="Glob pattern (e.g., '*.results.txt' or 'mlc')")
ap.add_argument("--out", default="codeml_summary.csv", help="Output CSV path")
ap.add_argument("--also-mlc", action="store_true",
                help="Also scan 'mlc' files in the folder if not matched by --glob")
args = ap.parse_args()

in_dir = Path(args.in_dir)
files = sorted(in_dir.glob(args.glob), key=lambda p: (len(p.stem), p.stem))
if args.also_mlc:
    files += [p for p in in_dir.glob("mlc") if p not in files]
if not files:
    print(f"No results found in {in_dir} matching {args.glob}", file=sys.stderr)
    sys.exit(1)

# Regex for dN/dS (or w), dN, dS
NUM = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
line_re = re.compile(
    rf"(?:dN/dS|w)\s*=\s*({NUM}).*?dN\s*=\s*({NUM}).*?dS\s*=\s*({NUM})",
    flags=re.IGNORECASE
)

rows, skipped = [], 0
for f in files:
    txt = f.read_text(errors="ignore")
    matches = line_re.findall(txt)
    if matches:
        omega, dN, dS = matches[-1]
        rows.append((f.stem, float(dN), float(dS), float(omega)))
    else:
        skipped += 1

out_path = Path(args.out)
with out_path.open("w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["gene","dN","dS","omega"])
    w.writerows(rows)

print(f"[OK] Wrote {len(rows)} rows → {out_path}")
if skipped:
    print(f"[WARN] Skipped {skipped} file(s) (no dN/dS line found).")
