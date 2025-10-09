#!/usr/bin/env python3
#this script is written by chatgpt
"""
plastid_cds_gc.py
Fetch plastid genomes by GenBank accession, extract CDS sequences,
and compute GC content of protein-coding genes only.

Usage:
    python plastid_cds_gc.py accessions.txt results.csv --email you@example.com [--api_key YOUR_NCBI_KEY]

Requirements:
    pip install biopython tqdm
"""

import argparse
import csv
import time
from io import StringIO
from Bio import Entrez, SeqIO
from tqdm import tqdm

def compute_gc(seq):
    seq = seq.upper()
    g = seq.count("G")
    c = seq.count("C")
    a = seq.count("A")
    t = seq.count("T")
    total = a + t + g + c
    return None if total == 0 else (g + c) / total

def fetch_genbank_record(accession):
    """Fetch the GenBank record for an accession."""
    handle = Entrez.efetch(db="nucleotide", id=accession, rettype="gb", retmode="text")
    data = handle.read()
    handle.close()
    recs = list(SeqIO.parse(StringIO(data), "genbank"))
    return recs[0] if recs else None

def main():
    parser = argparse.ArgumentParser(description="Compute CDS GC% for plastid genomes from GenBank accessions")
    parser.add_argument("accession_file", help="Text file of accession IDs, one per line")
    parser.add_argument("output_csv", help="Output CSV file name")
    parser.add_argument("--email", required=True, help="Email for NCBI Entrez")
    parser.add_argument("--api_key", default=None, help="(Optional) NCBI API key")
    parser.add_argument("--pause", type=float, default=0.4, help="Pause between NCBI queries (s)")
    args = parser.parse_args()

    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key

    with open(args.accession_file) as f:
        accessions = [line.strip() for line in f if line.strip() and not line.startswith("#")]

    rows = []
    errors = []

    for acc in tqdm(accessions, desc="Fetching plastid genomes"):
        try:
            record = fetch_genbank_record(acc)
            if not record:
                errors.append((acc, "No record returned"))
                time.sleep(args.pause)
                continue

            organism = record.annotations.get("organism", "")
            cds_seqs = []

            for feat in record.features:
                if feat.type == "CDS" and "translation" in feat.qualifiers:
                    seq = feat.extract(record.seq)
                    cds_seqs.append(str(seq))

            if not cds_seqs:
                gc = None
                total_len = 0
            else:
                joined = "".join(cds_seqs)
                gc = compute_gc(joined)
                total_len = len(joined)

            rows.append({
                "accession": acc,
                "organism": organism,
                "num_CDS": len(cds_seqs),
                "total_CDS_length": total_len,
                "CDS_GC_fraction": "" if gc is None else f"{gc:.6f}",
                "CDS_GC_percent": "" if gc is None else f"{gc*100:.3f}"
            })

        except Exception as e:
            errors.append((acc, str(e)))
        time.sleep(args.pause)

    # Write results
    with open(args.output_csv, "w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=["accession","organism","num_CDS","total_CDS_length","CDS_GC_fraction","CDS_GC_percent"])
        writer.writeheader()
        writer.writerows(rows)

    print(f"\n✅ Wrote {len(rows)} records to {args.output_csv}")
    if errors:
        print(f"⚠️ {len(errors)} errors: first few = {errors[:3]}")

if __name__ == "__main__":
    main()
