import pandas as pd
from Bio import SeqIO, pairwise2
from Bio.SeqUtils import seq1
import os
import pickle
import glob
from collections import Counter
import numpy as np
from scipy import stats


def load_spinach_annotations(csv_path: str):
    df = pd.read_csv(csv_path)
    df["icode"] = df["icode"].fillna("").astype(str)
    return df


def build_ref_library(df: pd.DataFrame):
    ref_lib = {}
    for chain, sub in df.groupby("chain"):
        sub = sub.sort_values(["resseq","icode"]).reset_index(drop=True)
        sub = sub[sub["resname"].isin([
            "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
            "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL"
        ])].copy()
        seq = "".join(seq1(x) for x in sub["resname"].tolist())
        ref_lib[str(chain)] = {
            "df": sub,
            "seq": seq,
            "pos_key": list(zip(sub["resseq"].tolist(), sub["icode"].tolist())),
        }
    return ref_lib


def read_fasta(fasta_path: str):
    return [(rec.id, str(rec.seq)) for rec in SeqIO.parse(fasta_path, "fasta")]


def pick_best_ref_chain(wt_seq: str, ref_lib: dict, min_cov: float = 0.7):
    best = (None, None, -1)
    for chain, ref in ref_lib.items():
        ref_seq = ref["seq"]
        aln = pairwise2.align.globalms(ref_seq, wt_seq, 2, -1, -10, -0.5, one_alignment_only=True)
        if not aln:
            continue
        aln = aln[0]
        ref_aln, wt_aln = aln.seqA, aln.seqB

        wt_len = len(wt_seq)
        aligned_wt = sum((b != "-") and (a != "-") for a, b in zip(ref_aln, wt_aln))
        cov = aligned_wt / max(1, wt_len)
        if cov < min_cov:
            continue
        if aln.score > best[2]:
            best = (chain, aln, aln.score)
    return best[0], best[1]


def liftover_annotations(ref_chain: str, aln, ref_lib: dict):
    ref_df = ref_lib[ref_chain]["df"].reset_index(drop=True)
    ref_aln, wt_aln = aln.seqA, aln.seqB
    rows = []
    i_ref = -1
    i_wt = -1
    for a, b in zip(ref_aln, wt_aln):
        if a != "-":
            i_ref += 1
        if b != "-":
            i_wt += 1
        if b == "-":
            continue
        row = {
            "wt_pos_1based": int(i_wt + 1),
            "wt_aa": b,
            "ref_chain": ref_chain,
        }
        if a != "-" and 0 <= i_ref < len(ref_df):
            r = ref_df.iloc[i_ref]
            row.update({
                "ref_pos_1based": int(i_wt + 1),
                "ref_resseq": int(r["resseq"]),
                "ref_icode": str(r["icode"]),
                "ref_resname": r["resname"],
                "ss3": r.get("ss3", pd.NA),
                "ss8": r.get("ss8", pd.NA),
                "rsa": r.get("rsa", pd.NA),
                "asa": r.get("asa", pd.NA),
                "surface_or_buried": r.get("surface_or_buried", pd.NA),
                "neighbor_count": r.get("neighbor_count", pd.NA),
                "mean_bfactor": r.get("mean_bfactor", pd.NA),
            })
        else:
            row.update({
                "ref_pos_1based": pd.NA,
                "ref_resseq": pd.NA,
                "ref_icode": pd.NA,
                "ref_resname": pd.NA,
                "ss3": pd.NA,
                "ss8": pd.NA,
                "rsa": pd.NA,
                "asa": pd.NA,
                "surface_or_buried": pd.NA,
                "neighbor_count": pd.NA,
                "mean_bfactor": pd.NA,
            })
        rows.append(row)
    return pd.DataFrame(rows)


def annotate_fasta_with_spinach(fasta_path: str, spinach_csv: str, out_csv: str, min_cov: float = 0.7):
    df = load_spinach_annotations(spinach_csv)
    ref_lib = build_ref_library(df)
    all_out = []
    for prot_id, wt_seq in read_fasta(fasta_path):
        best_chain, aln = pick_best_ref_chain(wt_seq, ref_lib, min_cov=min_cov)
        if best_chain is None:
            all_out.append(pd.DataFrame([{
                "protein_id": prot_id,
                "status": "no_match",
            }]))
            continue
        lifted = liftover_annotations(best_chain, aln, ref_lib)
        lifted.insert(0, "protein_id", prot_id)
        lifted.insert(1, "status", "ok")
        all_out.append(lifted)
    out = pd.concat(all_out, ignore_index=True)
    out.to_csv(out_csv, index=False)
    return out


def liftover_annotations_full(ref_chain: str, aln, ref_lib: dict):
    ref_df = ref_lib[ref_chain]["df"].reset_index(drop=True)
    ref_aln, wt_aln = aln.seqA, aln.seqB
    rows = []
    i_ref = -1
    i_wt = -1

    for a, b in zip(ref_aln, wt_aln):
        if a != "-":
            i_ref += 1
        if b != "-":
            i_wt += 1
        if b == "-":
            continue

        row = {
            "wt_pos_1based": int(i_wt + 1),
            "wt_aa": b,
            "ref_chain": ref_chain,
        }

        if a != "-" and 0 <= i_ref < len(ref_df):
            r = ref_df.iloc[i_ref]
            row.update({
                "ref_pos_1based": int(i_ref + 1),
                "ref_resseq": int(r["resseq"]),
                "ref_icode": str(r["icode"]),
                "ref_resname": r["resname"],
                "ss3": r.get("ss3", pd.NA),
                "ss8": r.get("ss8", pd.NA),
                "rsa": r.get("rsa", pd.NA),
                "asa": r.get("asa", pd.NA),
                "surface_or_buried": r.get("surface_or_buried", pd.NA),
                "neighbor_count": r.get("neighbor_count", pd.NA),
                "mean_bfactor": r.get("mean_bfactor", pd.NA),
            })
        else:
            row.update({
                "ref_pos_1based": pd.NA,
                "ref_resseq": pd.NA,
                "ref_icode": pd.NA,
                "ref_resname": pd.NA,
                "ss3": pd.NA,
                "ss8": pd.NA,
                "rsa": pd.NA,
                "asa": pd.NA,
                "surface_or_buried": pd.NA,
                "neighbor_count": pd.NA,
                "mean_bfactor": pd.NA,
            })
        rows.append(row)

    return pd.DataFrame(rows)


def parse_mutation(mut_str: str):
    old_aa = mut_str[0]
    new_aa = mut_str[-1]
    pos = int(mut_str[1:-1])
    return pos, old_aa, new_aa


def liftover_annotations_mutations(mutations: list, outgroup_annotations: pd.DataFrame):
    rows = []

    for mut_str in mutations:
        pos, old_aa, new_aa = parse_mutation(mut_str)

        outgroup_row = outgroup_annotations[outgroup_annotations['wt_pos_1based'] == pos]

        if len(outgroup_row) == 0:
            row = {
                "outgroup_pos_1based": pos,
                "outgroup_aa": old_aa,
                "ingroup_aa": new_aa,
                "mutation_string": mut_str,
                "wt_pos_1based": pd.NA,
                "ref_chain": pd.NA,
                "ref_pos_1based": pd.NA,
                "ref_resseq": pd.NA,
                "ref_icode": pd.NA,
                "ref_resname": pd.NA,
                "ss3": pd.NA,
                "ss8": pd.NA,
                "rsa": pd.NA,
                "asa": pd.NA,
                "surface_or_buried": pd.NA,
                "neighbor_count": pd.NA,
                "mean_bfactor": pd.NA,
            }
        else:
            outgroup_row = outgroup_row.iloc[0]
            row = {
                "outgroup_pos_1based": pos,
                "outgroup_aa": old_aa,
                "ingroup_aa": new_aa,
                "mutation_string": mut_str,
                "wt_pos_1based": outgroup_row["wt_pos_1based"],
                "ref_chain": outgroup_row["ref_chain"],
                "ref_pos_1based": outgroup_row.get("ref_pos_1based", pd.NA),
                "ref_resseq": outgroup_row.get("ref_resseq", pd.NA),
                "ref_icode": outgroup_row.get("ref_icode", pd.NA),
                "ref_resname": outgroup_row.get("ref_resname", pd.NA),
                "ss3": outgroup_row.get("ss3", pd.NA),
                "ss8": outgroup_row.get("ss8", pd.NA),
                "rsa": outgroup_row.get("rsa", pd.NA),
                "asa": outgroup_row.get("asa", pd.NA),
                "surface_or_buried": outgroup_row.get("surface_or_buried", pd.NA),
                "neighbor_count": outgroup_row.get("neighbor_count", pd.NA),
                "mean_bfactor": outgroup_row.get("mean_bfactor", pd.NA),
            }

        rows.append(row)

    return pd.DataFrame(rows)


def process_pkl_file(pkl_path: str, spinach_csv: str, out_dir: str, min_cov: float = 0.7):
    pkl_name = os.path.splitext(os.path.basename(pkl_path))[0]
    pkl_dir = os.path.join(out_dir, pkl_name)
    os.makedirs(pkl_dir, exist_ok=True)

    with open(pkl_path, 'rb') as f:
        data_list = pickle.load(f)[3]

    df = load_spinach_annotations(spinach_csv)
    ref_lib = build_ref_library(df)

    summary_rows = []

    for data_dict in data_list:
        for outgroup_name, outgroup_data in data_dict.items():
            outgroup_seq = outgroup_data['outgroup_seq']
            ingroup_mutations = outgroup_data['ingroup_mutations']

            outgroup_dir = os.path.join(pkl_dir, outgroup_name)
            os.makedirs(outgroup_dir, exist_ok=True)

            best_chain, aln = pick_best_ref_chain(outgroup_seq, ref_lib, min_cov=min_cov)

            if best_chain is None:
                summary_rows.append({
                    "pkl_file": pkl_name,
                    "outgroup_name": outgroup_name,
                    "type": "outgroup",
                    "ingroup_name": None,
                    "num_mutations": None,
                    "status": "no_match",
                    "length": len(outgroup_seq),
                    "best_chain": None,
                    "coverage": 0.0,
                    "alignment_score": None,
                    "annotated_residues": 0,
                    "output_file": None
                })
                print(f"  WARNING: Outgroup '{outgroup_name}' did not align to spinach. Skipping.")
                continue

            ref_aln, wt_aln = aln.seqA, aln.seqB
            aligned = sum((a != "-") and (b != "-") for a, b in zip(ref_aln, wt_aln))
            coverage = aligned / len(outgroup_seq)

            outgroup_annotations = liftover_annotations_full(best_chain, aln, ref_lib)

            outgroup_file = os.path.join(outgroup_dir, f"{outgroup_name}_outgroup.csv")
            outgroup_annotations.to_csv(outgroup_file, index=False)

            summary_rows.append({
                "pkl_file": pkl_name,
                "outgroup_name": outgroup_name,
                "type": "outgroup",
                "ingroup_name": None,
                "num_mutations": None,
                "status": "ok",
                "length": len(outgroup_seq),
                "best_chain": best_chain,
                "coverage": round(coverage, 3),
                "alignment_score": round(aln.score, 1),
                "annotated_residues": len(outgroup_annotations),
                "output_file": os.path.relpath(outgroup_file, out_dir)
            })

            for ingroup_data in ingroup_mutations:
                ingroup_name = ingroup_data['ingroup']
                mutations = ingroup_data['mutations']

                ingroup_annotations = liftover_annotations_mutations(mutations, outgroup_annotations)

                ingroup_file = os.path.join(outgroup_dir, f"{ingroup_name}_ingroup.csv")
                ingroup_annotations.to_csv(ingroup_file, index=False)

                summary_rows.append({
                    "pkl_file": pkl_name,
                    "outgroup_name": outgroup_name,
                    "type": "ingroup",
                    "ingroup_name": ingroup_name,
                    "num_mutations": len(mutations),
                    "status": "ok",
                    "length": len(ingroup_data['ingroup_seq']),
                    "best_chain": best_chain,
                    "coverage": round(coverage, 3),
                    "alignment_score": round(aln.score, 1),
                    "annotated_residues": len(ingroup_annotations),
                    "output_file": os.path.relpath(ingroup_file, out_dir)
                })

    summary_df = pd.DataFrame(summary_rows)
    summary_file = os.path.join(pkl_dir, "_summary.csv")
    summary_df.to_csv(summary_file, index=False)

    return summary_df


def process_all_pkl_files(pkl_dir: str, spinach_csv: str, out_dir: str, min_cov: float = 0.7, rp_type = "rpl"):
    os.makedirs(out_dir, exist_ok=True)

    all_summaries = []
    pkl_files = sorted(glob.glob(os.path.join(pkl_dir, "*.pkl")))

    if not pkl_files:
        print(f"No .pkl files found in {pkl_dir}")
        return None

    print(f"Found {len(pkl_files)} .pkl files")

    for i, pkl_path in enumerate(pkl_files, 1):
        pkl_name = os.path.basename(pkl_path)
        if rp_type in pkl_name:
            print(f"\n[{i}/{len(pkl_files)}] Processing {pkl_name}...")
            try:
                summary = process_pkl_file(pkl_path, spinach_csv, out_dir, min_cov)
                all_summaries.append(summary)
                outgroups = summary[summary['type'] == 'outgroup']
                ingroups = summary[summary['type'] == 'ingroup']
                print(f"  Outgroups: {len(outgroups)} ({(outgroups['status'] == 'ok').sum()} aligned)")
                print(f"  Ingroups: {len(ingroups)}")
            except Exception as e:
                print(f"  ERROR processing {pkl_name}: {e}")
                import traceback
                traceback.print_exc()
                continue
        else:
            continue

    if all_summaries:
        master_summary = pd.concat(all_summaries, ignore_index=True)
        master_summary.to_csv(os.path.join(out_dir, f"master_summary_{rp_type}.csv"), index=False)

        print("\n" + "="*60)
        print("SUMMARY")
        print("="*60)

        outgroups = master_summary[master_summary['type'] == 'outgroup']
        ingroups = master_summary[master_summary['type'] == 'ingroup']

        print(f"Total outgroups: {len(outgroups)}")
        print(f"  Successfully aligned: {(outgroups['status'] == 'ok').sum()}")
        print(f"  No match: {(outgroups['status'] == 'no_match').sum()}")
        print(f"\nTotal ingroups: {len(ingroups)}")
        print(f"  Total mutations annotated: {ingroups['num_mutations'].sum():.0f}")
        print(f"\nOutput directory: {out_dir}")
        print(f"Master summary: {os.path.join(out_dir, 'master_summary.csv')}")

        return master_summary
    else:
        print("No summaries generated.")
        return None


def collect_mutation_annotations(output_dir: str, mutation_type: str, analysis_columns: list, min_coverage: float = 0.0):
    if "->" in mutation_type:
        old_aa, new_aa = mutation_type.split("->")
    elif len(mutation_type) == 2:
        old_aa, new_aa = mutation_type[0], mutation_type[1]
    else:
        raise ValueError(f"Invalid mutation_type format: {mutation_type}. Use 'R->K' or 'RK'")

    ingroup_files = glob.glob(os.path.join(output_dir, "*", "*", "*_ingroup.csv"))

    print(f"Found {len(ingroup_files)} ingroup files")
    print(f"Looking for {old_aa}->{new_aa} mutations")
    print(f"Analyzing columns: {analysis_columns}\n")

    all_data = []

    for ingroup_file in ingroup_files:
        try:
            parts = ingroup_file.split(os.sep)
            pkl_name = parts[-3]
            outgroup_name = parts[-2]
            ingroup_name = os.path.basename(ingroup_file).replace("_ingroup.csv", "")
            df = pd.read_csv(ingroup_file)
            mask = (df['outgroup_aa'] == old_aa) & (df['ingroup_aa'] == new_aa)
            filtered = df[mask].copy()
            if len(filtered) == 0:
                continue
            filtered['pkl_file'] = pkl_name
            filtered['outgroup'] = outgroup_name
            filtered['ingroup'] = ingroup_name
            filtered['mutation_type'] = f"{old_aa}->{new_aa}"
            keep_cols = ['pkl_file', 'outgroup', 'ingroup', 'mutation_type',
                         'outgroup_pos_1based', 'mutation_string'] + analysis_columns
            keep_cols = [col for col in keep_cols if col in filtered.columns]
            all_data.append(filtered[keep_cols])
        except Exception as e:
            print(f"Error: {e} {ingroup_file}")
            continue

    if not all_data:
        print(f"No {old_aa}->{new_aa} mutations found!")
        return None, None

    collected_df = pd.concat(all_data, ignore_index=True)

    collected_df = collected_df.dropna(subset=analysis_columns, how='all')

    print(f"\nCollected {len(collected_df)} {old_aa}->{new_aa} mutations")
    print(f"From {collected_df['ingroup'].nunique()} unique ingroups")
    print(f"From {collected_df['outgroup'].nunique()} unique outgroups")
    print(f"From {collected_df['pkl_file'].nunique()} unique pkl files")

    summary_stats = {}

    for col in analysis_columns:
        if col not in collected_df.columns:
            continue

        col_data = collected_df[col].dropna()

        if len(col_data) == 0:
            summary_stats[col] = {
                'total_values': 0,
                'na_count': len(collected_df)
            }
            continue

        value_counts = col_data.value_counts().to_dict()
        value_props = (col_data.value_counts(normalize=True) * 100).to_dict()

        summary_stats[col] = {
            'total_values': len(col_data),
            'na_count': collected_df[col].isna().sum(),
            'unique_values': col_data.nunique(),
            'value_counts': value_counts,
            'value_percentages': {k: round(v, 2) for k, v in value_props.items()}
        }

    return collected_df, summary_stats


def print_summary_stats(summary_stats: dict):
    for col, stats in summary_stats.items():
        print(f"\n{'='*60}")
        print(f"Column: {col}")
        print(f"{'='*60}")
        print(f"Total annotated: {stats['total_values']}")
        print(f"Missing (NA): {stats['na_count']}")
        print(f"Unique values: {stats['unique_values']}")

        if 'value_counts' in stats:
            print(f"\nValue distribution:")
            for value, count in sorted(stats['value_counts'].items(),
                                       key=lambda x: x[1], reverse=True):
                pct = stats['value_percentages'][value]
                print(f"  {value}: {count} ({pct}%)")


def save_results(collected_df: pd.DataFrame, summary_stats: dict, enrichment_df: pd.DataFrame, output_path: str, mutation_type: str):
    base_name = output_path.replace('.csv', '')
    mutation_safe = mutation_type.replace('->', '_to_')

    collected_df.to_csv(f"{base_name}_{mutation_safe}_collected.csv", index=False)
    print(f"\nSaved: {base_name}_{mutation_safe}_collected.csv")

    summary_rows = []
    for col, stats in summary_stats.items():
        if 'value_counts' in stats:
            for value, count in stats['value_counts'].items():
                summary_rows.append({
                    'column': col,
                    'value': value,
                    'count': count,
                    'percentage': stats['value_percentages'][value],
                    'total_annotated': stats['total_values'],
                    'na_count': stats['na_count']
                })

    pd.DataFrame(summary_rows).to_csv(f"{base_name}_{mutation_safe}_summary.csv", index=False)
    print(f"Saved: {base_name}_{mutation_safe}_summary.csv")

    if enrichment_df is not None and len(enrichment_df) > 0:
        enrichment_df.to_csv(f"{base_name}_{mutation_safe}_enrichment.csv", index=False)
        print(f"Saved: {base_name}_{mutation_safe}_enrichment.csv")


if __name__ == "__main__":
    pkl_dir_path = "ingroup/outgroup/mapping"
    spinach_csv_path = "annotated/spinach/csv/path"
    out_dir_path = "/blue/juannanzhou/palash.sethi/Projects/protein_stability/results/structure_annotations/structure_annotations_wt" #Output directory where the processed pickle files will write their results (creating subdirectories for each pkl file and outgroup, with CSV files containing annotations)
    output_dir_path = "/blue/juannanzhou/palash.sethi/Projects/protein_stability/results/structure_annotations/structure_annotations_wt_testing" #Input directory where the function will read existing ingroup CSV files to collect and analyze mutation annotations
    
    master_summary = process_all_pkl_files(
        pkl_dir=pkl_dir_path,
        spinach_csv=spinach_csv_path,
        out_dir=out_dir_path,
        min_cov=0.7,
        rp_type="rps"
    )
    
    collected_df, summary_stats = collect_mutation_annotations(
        output_dir=output_dir_path,
        mutation_type="M->L",
        analysis_columns=['ss8', 'surface_or_buried']
    )
    
    if collected_df is not None:
        print_summary_stats(summary_stats)