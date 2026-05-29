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

################################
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

focal_species <-c("Acosmium_lentiscifolium_RB03", 
"Centrolobium_tomentosum_RB34", 
"Stylosanthes_scabra_BA14", 
"Platymiscium_pubescens_RB41", 
"Dalbergia_nigra_RB26", 
"Poiretia_bahiana_BA08", 
"Zornia_myriadena_BA12", 
"Dalea_aurea_TX01", 
"Eysenhardtia_texana_C19-1", 
"Dermatophyllum_secundiflorum_DASM", 
"Clitoria_mariana_TX13", 
"Periandra_mediterranea_MG02", 
"Dahlstedtia_pinnata_RB25", 
"Trifolium_pratense_CAVS", 
"Dipogon_lignosus_TX08", 
"Macroptilium_cf._erythroloma_MG08", 
"Phaseolus_acutifolius_PHAS", 
"Myrocarpus_frondosus_RB51", 
"Strongylodon_macrobotrys_RB50", 
"Erythrina_herbacea_ERHA", 
"Platycyamus_regnellii_RB33", 
"Coursetia_rostrata_BA02", 
"Luetzelburgia_bahiensis_BA04", 
"Vatairea_guianensis_RB37", 
"Sweetia_fruticosa_RB06", 
"Baptisia_sp._B23-2", 
"Camoensia_scandens_RB32", 
"Bowdichia_virgilioides_RB16", 
"Diplotropis_ferruginea_MG04", 
"Cyclolobium_brasiliense_RB11", 
"Poecilanthe_parviflora_RB09", 
"Harpalyce_brasiliana_MG11", 
"Tabaroa_caatingicola_BA01", 
"Ormosia_bahiensis_BA05", 
"Exostyles_venusta_RB08", 
"Holocalyx_balansae_RB30", 
"Zollernia_ilicifolia_RB07", 
"Harleyodendron_unifoliolatum_BA17", 
"Andira_humilis_MG14", 
"Hymenolobium_janeirense_BA06", 
"Papilionoideae_ancestral")

focal_species <-c("Clitoria_mariana_TX13", 
"Periandra_mediterranea_MG02", 
"Dahlstedtia_pinnata_RB25", 
"Trifolium_pratense_CAVS", 
"Dipogon_lignosus_TX08", 
"Macroptilium_cf._erythroloma_MG08", 
"Phaseolus_acutifolius_PHAS", 
"Myrocarpus_frondosus_RB51", 
"Strongylodon_macrobotrys_RB50", 
"Erythrina_herbacea_ERHA", 
"Platycyamus_regnellii_RB33", 
"Coursetia_rostrata_BA02",
"Papilionoideae_ancestral")

focal_species <-c("Silene_noctiflora","Silene_conica","Silene_ancestral")

focal_species <-c("Cymbaria","Monochasma")

focal_species <- c("BA04",
"C19",
"MG21",
"RB01",
"ERHA",
"MG08",
"TX08",
"TX13",
"GY01",
"BA02",
"AS01",
"BA08",
"BA01",
"MG04",
"DASM",
"RB26",
"RB34",
"MG14",
"TX01",
"RB11",
"RB50",
"RB06",
"RB37",
"BA17",
"RB30",
"RB07",
"RB08",
"RB16",
"BA05",
"MG11",
"RB09",
"RB32",
"BA12",
"CAVS",
"RB33",
"MG02",
"TR01",
"WF01")
###############################################
#write filtered sites showing substitution in focal groups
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

# Compute amino acid frequencies
aa_letters <- c("A","R","N","D","C","Q","E","G","H","I","L",
                "K","M","F","P","S","T","W","Y","V")

focal_species <- c("Cymbaria_daurica",
                   "Cymbaria_mongolica",
                   "Monochasma_Sheareri",
                   "Schwalbea_americana",
                   "Siphonostegia_chinensis")
ref_species <- "Orobanchaceae_ancestral"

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
ref_species <- "Geraniaceae_ancestral"

focal_species <-c("Acosmium_lentiscifolium_RB03", 
"Centrolobium_tomentosum_RB34", 
"Stylosanthes_scabra_BA14", 
"Platymiscium_pubescens_RB41", 
"Dalbergia_nigra_RB26", 
"Poiretia_bahiana_BA08", 
"Zornia_myriadena_BA12", 
"Dalea_aurea_TX01", 
"Eysenhardtia_texana_C19-1", 
"Dermatophyllum_secundiflorum_DASM", 
"Clitoria_mariana_TX13", 
"Periandra_mediterranea_MG02", 
"Dahlstedtia_pinnata_RB25", 
"Trifolium_pratense_CAVS", 
"Dipogon_lignosus_TX08", 
"Macroptilium_cf._erythroloma_MG08", 
"Phaseolus_acutifolius_PHAS", 
"Myrocarpus_frondosus_RB51", 
"Strongylodon_macrobotrys_RB50", 
"Erythrina_herbacea_ERHA", 
"Platycyamus_regnellii_RB33", 
"Coursetia_rostrata_BA02", 
"Luetzelburgia_bahiensis_BA04", 
"Vatairea_guianensis_RB37", 
"Sweetia_fruticosa_RB06", 
"Baptisia_sp._B23-2", 
"Camoensia_scandens_RB32", 
"Bowdichia_virgilioides_RB16", 
"Diplotropis_ferruginea_MG04", 
"Cyclolobium_brasiliense_RB11", 
"Poecilanthe_parviflora_RB09", 
"Harpalyce_brasiliana_MG11", 
"Tabaroa_caatingicola_BA01", 
"Ormosia_bahiensis_BA05", 
"Exostyles_venusta_RB08", 
"Holocalyx_balansae_RB30", 
"Zollernia_ilicifolia_RB07", 
"Harleyodendron_unifoliolatum_BA17", 
"Andira_humilis_MG14", 
"Hymenolobium_janeirense_BA06") 
ref_species <- "Papilionoideae_ancestral"

focal_species <-c("Clitoria_mariana_TX13", 
"Periandra_mediterranea_MG02", 
"Dahlstedtia_pinnata_RB25", 
"Trifolium_pratense_CAVS", 
"Dipogon_lignosus_TX08", 
"Macroptilium_cf._erythroloma_MG08", 
"Phaseolus_acutifolius_PHAS", 
"Myrocarpus_frondosus_RB51", 
"Strongylodon_macrobotrys_RB50", 
"Erythrina_herbacea_ERHA", 
"Platycyamus_regnellii_RB33", 
"Coursetia_rostrata_BA02")
ref_species <- "Papilionoideae_ancestral"

focal_species <-c("Silene_noctiflora","Silene_conica")
ref_species <- "Silene_fast"

focal_species <-c("BA04",
"C19",
"MG21",
"RB01",
"ERHA",
"MG08",
"TX08",
"TX13",
"GY01",
"BA02",
"AS01",
"BA08")
ref_species <- "ancestral_papilion"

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

#for fabaceae
aa_freq_df$group = rep('temp',980)
other_sp=c("Ateleia_glazioveana_RB01",
"Trischidium_molle_MG21",
"Amburana_cearensis_RB14",
"Myrospermum_sousanum_MYSM",
"Myroxylon_balsamum_RB29",
"Dipteryx_alata_RB24",
"Parkinsonia_aculeata_TX04")
other_sp=c("CC01",
"TX04",
"MYSM",
"RB14",
"RB29",
"RB51",
"RB24")
aa_freq_df$group[aa_freq_df$species %in% focal_species]='Focal Lineage'
aa_freq_df$group[aa_freq_df$species %in% other_sp]='Other'

# To control plotting order: grey first, red second, blue last
aa_freq_df$group <- factor(aa_freq_df$group, levels = c("Other", "Focal Lineage", "Orobanchaceae_ancestral"))

colors <- c("Other" = "grey", "Focal Lineage" = "red", "Orobanchaceae_ancestral" = "blue")

# PLOT
ggplot(aa_freq_df, aes(x = amino_acid, y = frequency, color = group)) +
  geom_point(size = 1, alpha = 0.5, position = position_jitter(width = 0.2, height = 0)) +
  scale_color_manual(values = colors) +
  scale_y_continuous(limits = c(0, 0.15)) +   # y-axis limit
  theme_bw(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(title = "Amino Acid Frequencies at Variable Sites",
       x = "Amino Acid",
       y = "Frequency",
       color = "Species Group")
    
    
################
#test significance of difference Wilcox rank sum
aa_freq_df_filtered <- aa_freq_df %>%
  filter(group %in% c("Other", "Focal Lineage")) %>%
  mutate(group = factor(group)) 


wilcox_results <- aa_freq_df_filtered %>%
  group_by(amino_acid) %>%
  summarise(
    groups_present = n_distinct(group),
    p_value = if(groups_present == 2) {
      wilcox.test(frequency ~ group, data = cur_data(), exact = FALSE)$p.value
    } else {
      NA_real_
    },
    W_statistic = if(groups_present == 2) {
      wilcox.test(frequency ~ group, data = cur_data(), exact = FALSE)$statistic
    } else {
      NA_real_
    },
    .groups = 'drop'
  ) %>%
  mutate(
    p_adj_bonferroni = p.adjust(p_value, method = "bonferroni"),
    significant_0.05 = ifelse(is.na(p_adj_bonferroni), "N/A", 
                              ifelse(p_adj_bonferroni < 0.05, "Yes", "No"))
  )

#output
print(wilcox_results)