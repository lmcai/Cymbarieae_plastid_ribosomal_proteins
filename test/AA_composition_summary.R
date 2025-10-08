library(ape)
library(dplyr)

#process the .state file from iqtree to get ancestral sequences for particular nodes
state_df <- read.table("CpRP.translated.fasta.state", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
ancestral_seqs <- state_df %>%
  group_by(Node) %>%
  summarise(sequence = paste(State, collapse = "")) %>%
  as.data.frame()

library(Biostrings)
library(ggplot2)

#filter for site show mutations in Cymbaria_daurica, Cymbaria_mongolica, Monochasma_Sheareri, Schwalbea_americana, Siphonostegia_chinensis
alignment <- readAAStringSet("CpRP.translated.fasta")
mat <- as.matrix(alignment)
mat <- toupper(mat)

# Define focal and reference taxa
focal_species <- c("Cymbaria_daurica",
          "Cymbaria_mongolica",
          "Monochasma_Sheareri",
          "Schwalbea_americana",
          "Siphonostegia_chinensis",
          "Orobanchaceae_ancestral")

sub_mat <- mat[focal_species, , drop = FALSE]

# Identify invariable sites among these taxa
is_invariant <- apply(sub_mat, 2, function(col) length(unique(col)) == 1)
filtered_mat <- mat[, !is_invariant, drop = FALSE]
filtered_aln <- AAStringSet(apply(filtered_mat, 1, paste0, collapse = ""))
names(filtered_aln) <- names(alignment)
writeXStringSet(filtered_aln, 'CpRP.Cymbarieae_mutate.fasta')

#visualize
aa_letters <- c("A","R","N","D","C","Q","E","G","H","I","L",
                "K","M","F","P","S","T","W","Y","V")
freq_list <- lapply(names(filtered_aln), function(sp) {
  seq_vec <- filtered_mat[sp, ]
  freq <- table(factor(seq_vec, levels = aa_letters))
  data.frame(
    species = sp,
    amino_acid = names(freq),
    frequency = as.numeric(freq) / sum(freq)
  )
})
aa_freq_df <- do.call(rbind, freq_list)