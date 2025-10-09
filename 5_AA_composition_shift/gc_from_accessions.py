#!/usr/bin/env python3
#This script is written by chatgpt to get GC content from a list of GenBank accession IDs
#Usage:
#python gc_from_accessions.py accessions.txt results.csv --email you@domain.com --api_key YOUR_KEY
"""
gc_from_accessions.py
Given a text file of GenBank accession IDs (one per line), fetch each record from NCBI,
compute GC% (ignoring ambiguous bases like N and gaps), and write results to CSV.

Dependencies:
    pip install biopython tqdm

Usage:
    python gc_from_accessions.py accessions.txt results.csv --email you@example.com --api_key YOUR_NCBI_KEY
"""

import sys
import csv
import time
import argparse
from Bio import Entrez, SeqIO
from tqdm import tqdm
from io import StringIO

def compute_gc(seq):
    # seq is a string. Count only A, T, G, C; ignore N, -, ?, other ambiguous letters.
    seq = seq.upper()
    a = seq.count("A")
    t = seq.count("T")
    g = seq.count("G")
    c = seq.count("C")
    total = a + t + g + c
    if total == 0:
        return None, 0  # no valid bases
    gc = (g + c) / total
    return gc, total

def fetch_fasta(accession):
    """Fetch FASTA from NCBI for a single accession. Returns (record, raw_text)."""
    # use efetch format=fasta or rettype=fasta
    handle = Entrez.efetch(db="nucleotide", id=accession, rettype="fasta", retmode="text")
    txt = handle.read()
    handle.close()
    # parse with SeqIO (from string)
    rec = list(SeqIO.parse(StringIO(txt), "fasta"))
    if len(rec) == 0:
        return None, txt
    return rec[0], txt

def fetch_genbank(accession):
    """Fetch GenBank (to extract organism name in header/description if needed)."""
    handle = Entrez.efetch(db="nucleotide", id=accession, rettype="gb", retmode="text")
    txt = handle.read()
    handle.close()
    recs = list(SeqIO.parse(StringIO(txt), "genbank"))
    return recs[0] if recs else None

def main():
    p = argparse.ArgumentParser()
    p.add_argument("accession_file", help="Text file with one accession per line")
    p.add_argument("out_csv", help="Output CSV file (accession,organism,length,gc_fraction,gc_percent)")
    p.add_argument("--email", required=True, help="Your email (required by NCBI Entrez)")
    p.add_argument("--api_key", default=None, help="(optional) NCBI API key to increase rate limit")
    p.add_argument("--pause", type=float, default=0.34, help="Seconds to wait between requests (0.34 = ~3 requests/sec)")
    p.add_argument("--fetch_genbank_for_organism", action="store_true",
                   help="Also fetch GenBank to get organism name if fasta header is insufficient.")
    args = p.parse_args()

    Entrez.email = args.email
    if args.api_key:
        Entrez.api_key = args.api_key

    # read accessions
    with open(args.accession_file) as fh:
        accessions = [line.strip() for line in fh if line.strip() and not line.startswith("#")]

    rows = []
    errors = []

    for acc in tqdm(accessions, desc="Accessions"):
        try:
            rec, raw = fetch_fasta(acc)
            if rec is None:
                # try GenBank fetch for diagnostics
                errors.append((acc, "No FASTA returned"))
                time.sleep(args.pause)
                continue

            seq_str = str(rec.seq)
            gc_frac, counted = compute_gc(seq_str)
            # determine organism: sometimes fasta header has organism in description
            organism = rec.description
            # optionally fetch GenBank for nicer organism name
            if args.fetch_genbank_for_organism:
                try:
                    gb = fetch_genbank(acc)
                    if gb and "organism" in gb.annotations:
                        organism = gb.annotations.get("organism", organism)
                except Exception:
                    pass

            rows.append({
                "accession": acc,
                "description": rec.description,
                "organism": organism,
                "length_bases_counted": counted,
                "sequence_length": len(seq_str),
                "gc_fraction": "" if gc_frac is None else f"{gc_frac:.6f}",
                "gc_percent": "" if gc_frac is None else f"{gc_frac*100:.4f}"
            })
            time.sleep(args.pause)
        except Exception as e:
            errors.append((acc, str(e)))
            # be conservative with NCBI
            time.sleep(args.pause)

    # write CSV
    fieldnames = ["accession","description","organism","sequence_length","length_bases_counted","gc_fraction","gc_percent"]
    with open(args.out_csv, "w", newline="") as outfh:
        writer = csv.DictWriter(outfh, fieldnames=fieldnames)
        writer.writeheader()
        for r in rows:
            writer.writerow(r)

    # Print summary
    print(f"Wrote {len(rows)} results to {args.out_csv}")
    if errors:
        print(f"{len(errors)} accessions had errors. Example: {errors[:5]}")

if __name__ == "__main__":
    main()
