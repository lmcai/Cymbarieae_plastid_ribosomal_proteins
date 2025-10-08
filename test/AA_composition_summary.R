library(ape)
library(dplyr)

#process the .state file from iqtree to get ancestral sequences for particular nodes
state_df <- read.table("CpRP.translated.fasta.state", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
ancestral_seqs <- state_df %>%
  group_by(Node) %>%
  summarise(sequence = paste(State, collapse = "")) %>%
  as.data.frame()

#Then manually add ancestral seq reconstruction to the fasta alignments

library(Biostrings)
library(ggplot2)

#filter for site show mutations in Cymbaria_daurica, Cymbaria_mongolica, Monochasma_Sheareri, Schwalbea_americana, Siphonostegia_chinensis
alignment <- readAAStringSet("CpRP.translated.fasta")
mat <- as.matrix(alignment)
mat <- toupper(mat)

# Define focal and reference taxa
#focal_species <- c("Cymbaria_daurica",
#          "Cymbaria_mongolica",
#          "Monochasma_Sheareri",
#          "Schwalbea_americana",
#          "Siphonostegia_chinensis",
#          "Orobanchaceae_ancestral")

focal_species <-c("C_macrophylla", 
"E_cheilantifolium", 
"E_tirfolium", 
"E_chrysanthum", 
"E_gruinum", 
"E_texanum", 
"G_incanum", 
"G_phaeum", 
"G_maderense", 
"M_emarginata", 
"M_marlothii", 
"P_australe", 
"P_dichondriofolium", 
"P_incrassatum", 
"P_extipulatum", 
"P_cotyledonis", 
"P_citronellum", 
"P_fulgidum", 
"P_nanum", 
"P_echinatum", 
"P_hortorum", 
"P_transvaalense", 
"P_myrrhifolium", 
"P_tetragonum", 
"H_bilobata",
"eurosids_ancestral")

sub_mat <- mat[focal_species, , drop = FALSE]

# Identify invariable sites among these taxa
is_invariant <- apply(sub_mat, 2, function(col) length(unique(col)) == 1)
filtered_mat <- mat[, !is_invariant, drop = FALSE]
filtered_aln <- AAStringSet(apply(filtered_mat, 1, paste0, collapse = ""))
names(filtered_aln) <- names(alignment)
writeXStringSet(filtered_aln, 'CpRP.Cymbarieae_mutate.fasta')

################################
#visualize
filtered_fasta <- "CpRP.Cymbarieae_mutate.fasta"
aln <- readAAStringSet(filtered_fasta)
mat <- as.matrix(aln)

# --------- Compute amino acid frequencies ----------
aa_letters <- c("A","R","N","D","C","Q","E","G","H","I","L",
                "K","M","F","P","S","T","W","Y","V")

#focal_species <- c("Cymbaria_daurica",
#                   "Cymbaria_mongolica",
#                   "Monochasma_Sheareri",
#                   "Schwalbea_americana",
#                   "Siphonostegia_chinensis")
#ref_species <- "Orobanchaceae_ancestral"

focal_species <-c("C_macrophylla", 
"E_cheilantifolium", 
"E_tirfolium", 
"E_chrysanthum", 
"E_gruinum", 
"E_texanum", 
"G_incanum", 
"G_phaeum", 
"G_maderense", 
"M_emarginata", 
"M_marlothii", 
"P_australe", 
"P_dichondriofolium", 
"P_incrassatum", 
"P_extipulatum", 
"P_cotyledonis", 
"P_citronellum", 
"P_fulgidum", 
"P_nanum", 
"P_echinatum", 
"P_hortorum", 
"P_transvaalense", 
"P_myrrhifolium", 
"P_tetragonum", 
"H_bilobata")
ref_species <- "eurosids_ancestral"
freq_list <- lapply(names(aln), function(sp) {
  seq_vec <- mat[sp, ]
  freq <- table(factor(seq_vec, levels = aa_letters))
  data.frame(
    species = sp,
    amino_acid = names(freq),
    frequency = as.numeric(freq) / sum(freq)
  )
})

aa_freq_df <- do.call(rbind, freq_list)

# --------- Assign groups and plotting order ----------
aa_freq_df$group <- ifelse(aa_freq_df$species %in% focal_species, "Focal Lineage",
                           ifelse(aa_freq_df$species == ref_species, "Orobanchaceae_ancestral", "Other"))

# To control plotting order: grey first, red second, blue last
aa_freq_df$group <- factor(aa_freq_df$group, levels = c("Other", "Focal Lineage", "Orobanchaceae_ancestral"))

colors <- c("Other" = "grey", "Focal Lineage" = "red", "Orobanchaceae_ancestral" = "blue")

# --------- Dot plot ----------
ggplot(aa_freq_df, aes(x = amino_acid, y = frequency, color = group)) +
  geom_point(size = 1.5, alpha = 0.6, position = position_jitter(width = 0.2, height = 0)) +
  scale_color_manual(values = colors) +
  theme_bw(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Amino Acid Frequencies at Variable Sites",
       x = "Amino Acid",
       y = "Frequency",
       color = "Species Group")