import pandas as pd
from Bio import Phylo, SeqIO

# ===== USER INPUT =====
state_file = "CpRP.Silene.cds.translated.fasta.state"
tree_file = "CpRP.Silene.cds.fas.labeled.tre"
alignment_file = "CpRP.Silene.cds.translated.fasta"

output_file = "test_branch_AA_flux_matrix.csv"
# ======================

AA = list("ARNDCQEGHILKMFPSTWYV")

# all 380 directional substitutions
SUBS = [f"{a}2{b}" for a in AA for b in AA if a != b]


def read_state_file(path):
    """Read IQ-TREE .state file"""
    df = pd.read_csv(path, sep="\t", comment="#")
    seqs = {}
    for node, g in df.groupby("Node", sort=False):
        seqs[node] = "".join(g["State"])
    return seqs


def read_alignment(path):
    """Read tip alignment"""
    seqs = {}
    for rec in SeqIO.parse(path, "fasta"):
        seqs[rec.id] = str(rec.seq)
    return seqs


def get_all_branches(tree):
    """Return all parent-child branches with branch length"""
    branches = []
    for parent in tree.find_clades(order="level"):
        for child in parent.clades:
            branches.append(
                (parent.name, child.name, child.branch_length)
            )
    return branches

tree = Phylo.read(tree_file, "newick")

ancestral = read_state_file('../result/'+state_file)
tips = read_alignment(alignment_file)

# merge ancestral and terminal sequences
seqs = {**ancestral, **tips}

branches = get_all_branches(tree)

results = []

for parent, child, branch_length in branches:
    if parent not in seqs or child not in seqs:
        print(f"Skipping {parent} -> {child} (sequence missing)")
        continue
    sp = seqs[parent]
    sc = seqs[child]
    if len(sp) != len(sc):
        raise ValueError(
            f"Length mismatch: {parent} ({len(sp)}) vs {child} ({len(sc)})"
        )
    counts = {s: 0 for s in SUBS}
    for a, b in zip(sp, sc):
        # ignore identical states
        if a == b:
            continue
        # ignore gaps/unknowns
        if a in "-X?" or b in "-X?":
            continue
        key = f"{a}2{b}"
        if key in counts:
            counts[key] += 1
    row = {
        "branch": f"{parent}->{child}",
        "branch_length": branch_length
    }
    row.update(counts)
    results.append(row)


flux_df = pd.DataFrame(results)

flux_df.to_csv(output_file, index=False)

print(f"Wrote {len(flux_df)} branches")
print(f"Output: {output_file}")

############################
#Sum over for each species


import pandas as pd
from Bio import Phylo

flux_file = "Geranium_branch_AA_flux_matrix.csv"
start_node = "node27"
output_file = f"Geranium_tip_AA_flux_matrix.csv"

def get_parent_map(tree):
    """child -> parent lookup"""
    parent_map = {}
    for parent in tree.find_clades(order="level"):
        for child in parent.clades:
            parent_map[child] = parent
    return parent_map


tree = Phylo.read(tree_file, "newick")
flux_df = pd.read_csv(flux_file)

# branch name -> substitution vector
branch_flux = flux_df.set_index("branch")

# all substitution columns
sub_cols = list(branch_flux.columns)

# locate start node
start_clade = next(tree.find_clades(name=start_node), None)

if start_clade is None:
    raise ValueError(f"Node '{start_node}' not found in tree")

# build parent lookup
parent_map = get_parent_map(tree)

results = []

# iterate over descendant tips
for tip in start_clade.get_terminals():
    current = tip
    path_branches = []
    # walk upward until reaching start node
    while current != start_clade:
        parent = parent_map[current]
        branch_name = f"{parent.name}->{current.name}"
        path_branches.append(branch_name)
        current = parent
    # initialize counts
    totals = pd.Series(0, index=sub_cols, dtype=int)
    # sum branch vectors
    for branch in path_branches:
        if branch not in branch_flux.index:
            print(f"Warning: branch missing from flux file: {branch}")
            continue
        totals += branch_flux.loc[branch]
    row = {
        "species": tip.name
    }
    row.update(totals.to_dict())
    results.append(row)

out_df = pd.DataFrame(results)
out_df.to_csv(output_file, index=False)

