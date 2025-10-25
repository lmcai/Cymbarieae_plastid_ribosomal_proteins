import os
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord
from Bio.Align import MultipleSeqAlignment
import glob

# Ordered list of target species
target_species = [
    "Pedicularis_muscicola",
    "Pedicularis_longiflora",
    "Castilleja_paramensis",
    "Lathraea_squamaria",
    "Euphrasia_regelii",
    "Brandisia_swinglei",
    "Melasma_physalodes",
    "Alectra_sessiliflora",
    "Aeginetia_indica",
    "Orobanche_crenata",
    "Aphyllon_fasciculatum",
    "Cymbaria_daurica",
    "Cymbaria_mongolica",
    "Monochasma_Sheareri",
    "Siphonostegia_chinensis",
    "Schwalbea_americana",
    "Lindenbergia_philippensis",
    "Rehmannia_glutinosa",
    "Rehmannia_elata",
    "Rehmannia_henryi",
    "Triaenophora_shennongjiaensis",
    "Paulownia_elongata",
    "Paulownia_catalpifolia",
    "Erythranthe_lutea"
]

# Output directory
output_dir = "phylip_alignments"
os.makedirs(output_dir, exist_ok=True)

# Open log file
log_file_path = os.path.join(output_dir, "alignment_log.txt")
log_file = open(log_file_path, "w")

# Counter for naming output files
counter = 1

# Read and process all FASTA files (now using .fas extension)
fasta_files = glob.glob("*.fas")
if not fasta_files:
    log_file.write("No .fas files found.\n")
    log_file.close()
    exit()

for fasta_file in fasta_files:
    log_file.write(f"Processing {fasta_file}...\n")
    try:
        records = list(SeqIO.parse(fasta_file, "fasta"))
    except Exception as e:
        log_file.write(f"Error reading {fasta_file}: {e}\n")
        continue

    # Find Erythranthe_lutea sequence
    erythranthe_seq = None
    for record in records:
        if "Erythranthe_lutea" in record.id:
            erythranthe_seq = record
            break

    if not erythranthe_seq:
        log_file.write(f"No sequence for 'Erythranthe_lutea' in {fasta_file}. Skipping.\n")
        continue

    # Process each target species in order
    for species in target_species:
        other_seq = None
        for record in records:
            if species in record.id:
                other_seq = record
                break

        if not other_seq:
            log_file.write(f"WARNING: {species} not found in {fasta_file}\n")
            continue

        # Create codeml-compatible PHYLIP file
        output_filename = f"{counter}.phy"
        output_path = os.path.join(output_dir, output_filename)

        seq1 = str(erythranthe_seq.seq).upper()
        seq2 = str(other_seq.seq).upper()

        with open(output_path, "w") as out:
            out.write(f" 2 {len(seq1)}\n")
            out.write(f"erythranthe {seq1}\n")
            out.write(f"other       {seq2}\n")

        log_file.write(f"Created: {output_filename} (Erythranthe: {erythranthe_seq.id}, Other: {other_seq.id})\n")
        counter += 1

log_file.write(f"Finished processing. Created {counter - 1} alignments.\n")
log_file.close()
