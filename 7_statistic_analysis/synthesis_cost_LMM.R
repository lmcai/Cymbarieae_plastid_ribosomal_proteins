# Load libraries
library(tidyverse)
library(lme4)
library(lmerTest)

# ==========================================
# 1. LOAD DATA

#counts_df <- read_csv("per_branch_AA_flux.iqtree.csv")
counts_df <- read_csv("per_branch_AA_flux.mapnh.csv")
#cost_df <- read_csv("Chen_Nielsen_AA_cost.csv")
cost_df <- read_csv("AA_cost.csv")
#blosum matrix
blosum_df <- read.csv("blosum62.csv", row.names = 1)
blosum_mat <- as.matrix(blosum_df)

# Cost measures to test (columns of AA_cost.csv)
cost_measures <- c("Protein_cost_yeast_Chen_Nielsen", "Glucose_cost_yeast_Chen_Nielsen",
                   "ATP_cost_Arabidopsis", "Molecular_weight")

# ==========================================
# 2. PREPARE COST MATRIX & BLOSUM CATEGORIES

meta_cols <- c("branch", "branch_type", "clade", "branch_length")
transitions <- setdiff(names(counts_df), meta_cols)

# Function to calculate cost difference (Derived - Ancestral)
# (aa_costs is set for each cost measure in the loop below)
get_delta_cost <- function(pair) {
  from_aa <- substr(pair, 1, 1)
  to_aa <- substr(pair, 3, 3)
  return(aa_costs[to_aa] - aa_costs[from_aa])
}

# Function to categorize by BLOSUM score
get_blosum_category <- function(pair) {
    from_aa <- substr(pair, 1, 1)
    to_aa <- substr(pair, 3, 3)
    score <- blosum_mat[from_aa, to_aa]
    if (score > 0) {
        return("Similar")
    } else if (score < 0) {
        return("Dissimilar")
    }
}

# Categorize all 380 transition pairs into Similar / Dissimilar
blosum_categories <- sapply(transitions, get_blosum_category)

# Identify which columns belong to which group
similar_transitions <- transitions[blosum_categories == "Similar"]
dissimilar_transitions <- transitions[blosum_categories == "Dissimilar"]

count_matrix <- counts_df %>% select(all_of(transitions))

# Pairwise contrasts among the four cells
# (coefficients: Intercept, branch_type1, similarity_groupDissimilar, interaction)
contrast_L <- rbind(`FG-BG_Similar`    = c(0, 1, 0, 0),
                    `FG-BG_Dissimilar` = c(0, 1, 0, 1),
                    `Dis-Sim_BG`       = c(0, 0, 1, 0),
                    `Dis-Sim_FG`       = c(0, 0, 1, 1))

for (cost_measure in cost_measures) {
  aa_costs <- setNames(cost_df[[cost_measure]], cost_df$Abbreviation)
  # Calculate the delta cost for all 380 transition pairs
  delta_cost_vector <- sapply(transitions, get_delta_cost)
  # ==========================================
  # 3. CALCULATE GROUPED FLUX PER BRANCH
  flux_matrix <- sweep(count_matrix, MARGIN = 2, STATS = delta_cost_vector, FUN = "*")
  # Counts of cost-saving (delta < 0) and cost-increasing (delta > 0) substitutions
  saving_matrix <- sweep(count_matrix, MARGIN = 2, STATS = as.numeric(delta_cost_vector < 0), FUN = "*")
  increase_matrix <- sweep(count_matrix, MARGIN = 2, STATS = as.numeric(delta_cost_vector > 0), FUN = "*")
  branch_df <- counts_df
  # Sum flux and counts exclusively for SIMILAR pairs
  branch_df$flux_Similar <- rowSums(flux_matrix[, similar_transitions, drop=FALSE])
  branch_df$subs_Similar <- rowSums(count_matrix[, similar_transitions, drop=FALSE])
  branch_df$nsaving_Similar <- rowSums(saving_matrix[, similar_transitions, drop=FALSE])
  branch_df$nincrease_Similar <- rowSums(increase_matrix[, similar_transitions, drop=FALSE])
  # Sum flux and counts exclusively for DISSIMILAR pairs
  branch_df$flux_Dissimilar <- rowSums(flux_matrix[, dissimilar_transitions, drop=FALSE])
  branch_df$subs_Dissimilar <- rowSums(count_matrix[, dissimilar_transitions, drop=FALSE])
  branch_df$nsaving_Dissimilar <- rowSums(saving_matrix[, dissimilar_transitions, drop=FALSE])
  branch_df$nincrease_Dissimilar <- rowSums(increase_matrix[, dissimilar_transitions, drop=FALSE])

  # ==========================================
  # 4. RESHAPE TO LONG FORMAT & NORMALIZE
  counts_long <- branch_df %>%
    select(branch, branch_type, clade, branch_length,
           flux_Similar, flux_Dissimilar, subs_Similar, subs_Dissimilar,
           nsaving_Similar, nsaving_Dissimilar, nincrease_Similar, nincrease_Dissimilar) %>%
    pivot_longer(
      cols = starts_with("flux_") | starts_with("subs_") | starts_with("nsaving_") | starts_with("nincrease_"),
      names_to = c(".value", "similarity_group"),
      names_pattern = "(.*)_(.*)"   # Separates "flux", "subs", "nsaving" or "nincrease" from "Similar"/"Dissimilar"
    ) %>%
    filter(branch_length > 1e-5) %>%
    mutate(
      normalized_flux_by_subs = ifelse(subs == 0, 0, flux / subs),
      nchanging = nsaving + nincrease,
      prop_saving = ifelse(nchanging == 0, NA, nsaving / nchanging)
    )

  # ==========================================
  # 5. STATISTICAL TESTING (MIXED-EFFECTS MODEL)
  counts_long$branch_type <- as.factor(counts_long$branch_type)
  counts_long$similarity_group <- factor(counts_long$similarity_group, levels = c("Similar", "Dissimilar"))
  # (A) Main Model: cost flux per substitution,
  # weighted by the number of substitutions
  # Test for an interaction between branch type and mutation similarity
  counts_A <- counts_long %>% filter(subs > 0)
  model_A <- lmer(normalized_flux_by_subs ~ branch_type * similarity_group + (1 | clade),
                  weights = subs,
                  data = counts_A)
  print(summary(model_A))
  print(contest(model_A, contrast_L, joint = FALSE))

  # (B) Proportion of cost-saving substitutions among cost-changing substitutions,
  # weighted by the number of cost-changing substitutions
  counts_B <- counts_long %>% filter(nchanging > 0)
  model_B <- lmer(prop_saving ~ branch_type * similarity_group + (1 | clade),
                  weights = nchanging,
                  data = counts_B)
  print(summary(model_B))
  print(contest(model_B, contrast_L, joint = FALSE))
}
