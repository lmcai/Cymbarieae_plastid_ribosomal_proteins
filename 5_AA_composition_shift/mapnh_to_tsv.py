#!/usr/bin/env python3
"""
Sum Map-NH substitution counts over the branches of one or more focal clades.

Focal branches = the stem branch of each named clade + every branch inside it.
The clade is found by its node label in the labeled tree; its branches are then
matched (by descendant tips) to the Bio++ branch ids used as column names in the
Map-NH .count files.

Usage:
  python3 mapnh_to_tsv.py \
      --counts   res_mapnh/sites/CpRP.Cymbarieae \
      --id-tree  CpRP.Cymbarieae.ids.nhx \
      --tree     CpRP.Cymbarieae.labeled.tre \
      --focal    Cymbarieae \
      --out      CpRP.Cymbarieae.sub_counts.tsv

  --counts   Map-NH output prefix (reads PREFIX_X->Y.count)
  --id-tree  NHX tree given to bppml/Map-NH ([&&NHX:ND=id] on every node)
  --tree     Newick tree with internal node labels
  --focal    label(s) of focal clade(s), comma-separated
  --out      output tsv: substitution, type, count
"""
import argparse
import glob
import re


def parse(newick):
    """Return list of (tip_set, label, nd) for every node."""
    s = re.sub(r"\s", "", open(newick).read()).rstrip(";")
    nodes, pos = [], 0

    def node():
        nonlocal pos
        tips = set()
        if s[pos] == "(":
            pos += 1
            while True:
                tips |= node()
                if s[pos] == ",":
                    pos += 1
                elif s[pos] == ")":
                    pos += 1
                    break
        m = re.match(r"([^:,()\[;]*)(?::[^,()\[;]*)?(\[[^\]]*\])?", s[pos:])
        pos += m.end()
        label, comment = m.group(1), m.group(2) or ""
        if not tips:
            tips = {label}
        nd = re.search(r"ND=(\d+)", comment)
        nodes.append((frozenset(tips), label, nd.group(1) if nd else None))
        return tips

    node()
    return nodes


ap = argparse.ArgumentParser()
for a in ("--counts", "--id-tree", "--tree", "--focal", "--out"):
    ap.add_argument(a, required=True)
args = ap.parse_args()

# clade tip sets of the focal labels
labeled = parse(args.tree)
focal_clades = []
for lab in args.focal.split(","):
    hits = [t for t, l, _ in labeled if l == lab]
    if not hits:
        raise SystemExit(f"label '{lab}' not found in {args.tree}")
    focal_clades.append(hits[0])

# Bio++ ids of every node whose tips lie inside a focal clade (stem + internal + tips)
focal = {nd for t, _, nd in parse(args.id_tree)
         if nd is not None and any(t <= c for c in focal_clades)}
print(f"focal branch ids ({len(focal)}): {','.join(sorted(focal, key=int))}")

rows = []
for path in sorted(glob.glob(glob.escape(args.counts) + "_*->*.count")):
    sub = path[len(args.counts) + 1:-len(".count")]
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        cols = [i for i, b in enumerate(header) if b in focal]
        total = sum(float(line.split("\t")[i]) for line in f for i in cols)
    if round(total, 3) > 0:
        rows.append(f"{sub}\tingroup\t{round(total, 3)}")

with open(args.out, "w") as f:
    f.write("substitution\ttype\tcount\n" + "\n".join(rows) + "\n")
