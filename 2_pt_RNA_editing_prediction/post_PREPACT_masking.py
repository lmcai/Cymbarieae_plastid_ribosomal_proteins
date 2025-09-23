import os
import csv
import re
from glob import glob
from Bio import SeqIO

# Get all CSV files in current directory
csv_files = glob("*.csv")

for csv_file in csv_files:
    # Extract base name (prefix) for matching fasta file
    base = csv_file.split('.')[0]
    fasta_file = f"../Input_genome_annotation/{base}.fasta"
    masked_fasta_file = f"{base}_mask.masked.fasta"

    if not os.path.exists(fasta_file):
        print(f"FASTA file {fasta_file} not found for {csv_file}")
        continue

    # Collect positions to mask
    positions_to_mask = set()

    with open(csv_file, newline='') as f:
        reader = csv.reader(f)
        headers = next(reader)  # Skip header
        for row in reader:
            match = re.search(r'eU(\d+)', row[1])
            if match:
                pos = int(match.group(1))
                positions_to_mask.add(pos)

    print(f"{csv_file}: Masking positions {sorted(positions_to_mask)}")

    # Read FASTA and apply masking
    for record in SeqIO.parse(fasta_file, "fasta"):
        seq = list(str(record.seq))
        for pos in positions_to_mask:
            if 1 <= pos <= len(seq):
                seq[pos - 1] = 'N'  # 1-based to 0-based
        seq = "".join(seq)
        
    # Write masked fasta
    with open(masked_fasta_file, "w") as out_f:
        out_f.write(f">{base}\n"+seq+'\n')

    print(f"Masked FASTA saved to: {masked_fasta_file}")
