import csv

def load_species_mapping(csv_file):
    """Load species name to ID mapping from csv file."""
    mapping = {}
    with open(csv_file, newline='', encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            species = row["Species_name"].strip()
            id_val = row["ID"].strip()
            mapping[id_val.lower()] = species
    return mapping

def update_fasta_headers(fasta_in, fasta_out, mapping):
    """Update FASTA headers by prepending species name based on ID."""
    with open(fasta_in) as fin, open(fasta_out, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                header = line.strip()
                species_name = None
                for id_key, sp_name in mapping.items():
                    if id_key in header.lower():
                        species_name = sp_name
                        break
                if species_name:
                    new_header = f">{species_name}_{header[1:]}\n"
                    fout.write(new_header)
                else:
                    fout.write(line)  # unchanged if no match
            else:
                fout.write(line)

if __name__ == "__main__":
    csv_file = "sp_ID.csv"        # <-- your file
    fasta_in = "input.fasta"      # <-- replace with your input fasta
    fasta_out = "output.fasta"    # <-- result

    mapping = load_species_mapping(csv_file)
    update_fasta_headers(fasta_in, fasta_out, mapping)
