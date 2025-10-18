import pandas as pd
from Bio import Phylo, SeqIO
from collections import Counter


# ========== USER INPUT ==========
state_file = "CpRP.Fabaceae_filtered.aa.fasta.state"
tree_file = "CpRP.Fabaceae_filtered.labeled.tre"
alignment_file = "CpRP.Fabaceae_filtered.aa.fasta"
ancestor_start = "node12"       # ancestor node
clade_root = "node11"       # clade root
#key_branches = [("Node13", "Cymbarieae"), ("Cymbarieae", "Node11")]
# ===============================


def read_state_file(path):
    """Read IQ-TREE .state file, return dict {node: sequence}"""
    df = pd.read_csv(path, sep="\t", comment="#")
    seqs = {}
    for node, g in df.groupby("Node"):
        seq = "".join(g["State"])
        seqs[node] = seq
    return seqs


def read_alignment(path):
    """Read tip amino acid alignment"""
    seqs = {}
    for rec in SeqIO.parse(path, "fasta"):
        seqs[rec.id] = str(rec.seq)
    return seqs


def get_branches(tree, ancestor_name, root_name):
    """Return list of (parent, child) pairs from ancestor->root and all descendants of root"""
    ancestor = next(tree.find_clades(name=ancestor_name))
    root = next(tree.find_clades(name=root_name))
    pairs = [(ancestor.name, root.name)]
    for parent in root.find_clades(order="level"):
        for child in parent.clades:
            pairs.append((parent.name, child.name))
    return pairs


# ===== MAIN =====
print("Reading data...")
tree = Phylo.read(tree_file, "newick")
ancestral = read_state_file(state_file)
tips = read_alignment(alignment_file)

# merge both ancestral and tip sequences
seqs = {**ancestral, **tips}

branches = get_branches(tree, ancestor_start, clade_root)

branch_changes = {}
subs = Counter()

for parent, child in branches:
    if parent not in seqs or child not in seqs:
        continue
    sp, sc = seqs[parent], seqs[child]
    if len(sp) != len(sc):
        raise ValueError(f"Length mismatch for {parent} and {child}")
    # count substitutions ignoring gaps
    diffs = [(i + 1, a, b) for i, (a, b) in enumerate(zip(sp, sc))
             if a != b and a != '-' and b != '-']
    branch_changes[f"{parent}->{child}"] = len(diffs)
    subs.update([f"{a}->{b}" for _, a, b in diffs])
    # detailed output for key branches
    if (parent, child) in key_branches:
        print(f"\n=== Specific amino acid changes for {parent} -> {child} ===")
        for site, a, b in diffs:
            print(f"Site {site}: {a} → {b}")
        print(f"Total changes: {len(diffs)}")

# ---- Summary outputs ----
summary_df = pd.DataFrame(
    [{"branch": k, "num_changes": v} for k, v in branch_changes.items()]
)
summary_df.to_csv("Fabaceae_branch_substitution_summary.csv", index=False)

sub_df = pd.DataFrame(
    [{"substitution": k, "count": v} for k, v in subs.items()]
)
sub_df.to_csv("Fabaceae_substitution_type_counts.csv", index=False)

#print("\nWritten:")
#print(" - Cymbarieae_branch_substitution_summary.csv (per branch counts)")
#print(" - Cymbarieae_substitution_type_counts.csv (AA→AA counts)")
