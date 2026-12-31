#!/usr/bin/env python3
"""
Per-branch amino-acid substitution (flux) matrix from Map-NH output, in the same
layout as the IQ-TREE-derived per_branch_AA_flux.csv.

Rows, branch names (parent->child), branch_type, clade and branch_length are copied
unchanged from the template; only the 380 substitution columns are replaced by
Map-NH expected counts (summed over all sites on that branch).

Each template branch is matched to a Bio++ branch by the set of tips below it
(either side of the branch), so the two trees may be rooted differently. If a
template branch corresponds to the two root branches of the Bio++ tree, their
counts are added.

Usage:
  python3 mapnh_branch_flux.py \
      --template per_branch_AA_flux.csv \
      --clade 1 res_mapnh/Cymbarieae/CpRP.Cymbarieae         CpRP.Cymbarieae.ids.nhx \
      --clade 2 res_mapnh/Fabaceae/CpRP.Fabaceae_filtered    CpRP.Fabaceae_filtered.ids.nhx \
      --clade 3 res_mapnh/Geranium/CpRP.Geranium             CpRP.Geranium.ids.nhx \
      --clade 4 res_mapnh/Silene/CpRP.Silene                 CpRP.Silene.ids.nhx \
      --out per_branch_AA_flux.mapnh.csv

  --clade CODE PREFIX IDTREE   clade code as in the template's 'clade' column,
                               Map-NH prefix (reads PREFIX_X->Y.count), and the NHX
                               tree with Bio++ node IDs used for bppml / Map-NH
"""
import argparse
import csv
import glob
import re
import sys
from collections import defaultdict


def parse_nhx(path):
    """Return {nd_id: frozenset(tips)} for every non-root node, and the set of all tips."""
    s = re.sub(r"\s", "", open(path).read()).rstrip(";")
    pos = 0
    out = {}

    def node(is_root=False):
        nonlocal pos
        tips = set()
        if s[pos] == "(":
            pos += 1
            while True:
                tips |= node()
                if s[pos] == ",":
                    pos += 1
                else:
                    pos += 1
                    break
        m = re.match(r"([^:,()\[;]*)(?::[^,()\[;]*)?(\[[^\]]*\])?", s[pos:])
        pos += m.end()
        if not tips:
            tips = {m.group(1)}
        nd = re.search(r"ND=(\d+)", m.group(2) or "")
        if not is_root:
            out[nd.group(1)] = frozenset(tips)
        return tips

    alltips = frozenset(node(is_root=True))
    return out, alltips


def read_counts(prefix):
    """Return {'X->Y': {branch_id: summed count}}."""
    files = glob.glob(glob.escape(prefix) + "_*->*.count")
    if not files:
        sys.exit(f"No Map-NH count files found for prefix {prefix}")
    res = {}
    for f in files:
        sub = f[len(prefix) + 1:-len(".count")]
        with open(f) as fh:
            header = fh.readline().rstrip("\n").split("\t")[1:]
            tot = [0.0] * len(header)
            for line in fh:
                v = line.rstrip("\n").split("\t")[1:]
                for i, x in enumerate(v):
                    tot[i] += float(x)
        res[sub] = dict(zip(header, tot))
    return res


ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--template", required=True)
ap.add_argument("--clade", nargs=3, action="append", required=True, metavar=("CODE", "PREFIX", "IDTREE"))
ap.add_argument("--out", required=True)
ap.add_argument("--digits", type=int, default=4)
a = ap.parse_args()

rows = list(csv.reader(open(a.template)))
header, body = rows[0], rows[1:]
subcols = header[4:]                                   # e.g. A2R -> 'A->R'

out_rows = [header]
for code, prefix, idtree in a.clade:
    crow = [r for r in body if r[2] == code]
    if not crow:
        sys.exit(f"No template rows with clade = {code}")

    # template tree for this clade, from its parent->child edges
    children = defaultdict(list)
    parents = set()
    for r in crow:
        p, c = r[0].split("->")
        children[p].append(c)
        parents.add(p)

    def tipset(n):
        return frozenset([n]) if n not in children else frozenset(t for c in children[n] for t in tipset(c))

    bpp, bpp_all = parse_nhx(idtree)
    counts = read_counts(prefix)

    for r in crow:
        child = r[0].split("->")[1]
        S = tipset(child)
        ids = [nd for nd, T in bpp.items() if T == S or (bpp_all - T) == S]
        if not ids:
            sys.exit(f"[clade {code}] branch {r[0]} (tips: {','.join(sorted(S))}) has no match in {idtree}")
        if len(ids) > 2:
            sys.exit(f"[clade {code}] branch {r[0]} matches several Bio++ branches: {ids}")
        vals = []
        for col in subcols:
            x, y = col.split("2")
            per_branch = counts.get(f"{x}->{y}", {})
            vals.append(round(sum(per_branch.get(i, 0.0) for i in ids), a.digits))
        out_rows.append(r[:4] + [f"{v:g}" for v in vals])
    print(f"clade {code}: {len(crow)} branches matched ({prefix})")

with open(a.out, "w", newline="") as f:
    csv.writer(f).writerows(out_rows)
print(f"Wrote {a.out}: {len(out_rows) - 1} branches x {len(subcols)} substitution types")
