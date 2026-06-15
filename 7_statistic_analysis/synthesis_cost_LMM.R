# Load libraries
library(tidyverse)
library(lme4)    
library(lmerTest)

# ==========================================
# 1. LOAD DATA

counts_df <- read_csv("per_branch_AA_flux.csv") 
cost_df <- read_csv("Chen_Nielsen_AA_cost.csv") 
#blosum matrix
blosum_df <- read.csv("blosum62.csv", row.names = 1)
blosum_mat <- as.matrix(blosum_df)

# ==========================================
# 2. PREPARE COST MATRIX & BLOSUM CATEGORIES

aa_costs <- setNames(cost_df$Protein_cost, cost_df$Abbreviation)
meta_cols <- c("branch", "branch_type", "clade", "branch_length") 
transitions <- setdiff(names(counts_df), meta_cols)

# Function to calculate cost difference (Derived - Ancestral)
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

# Calculate the delta cost for all 380 transition pairs
delta_cost_vector <- sapply(transitions, get_delta_cost)

# Categorize all 380 transition pairs into Similar / Dissimilar
blosum_categories <- sapply(transitions, get_blosum_category)

# Identify which columns belong to which group
similar_transitions <- transitions[blosum_categories == "Similar"]
dissimilar_transitions <- transitions[blosum_categories == "Dissimilar"]

# ==========================================
# 3. CALCULATE GROUPED FLUX PER BRANCH

count_matrix <- counts_df %>% select(all_of(transitions))
flux_matrix <- sweep(count_matrix, MARGIN = 2, STATS = delta_cost_vector, FUN = "*")

# Sum flux and counts exclusively for SIMILAR pairs
counts_df$flux_Similar <- rowSums(flux_matrix[, similar_transitions, drop=FALSE])
counts_df$subs_Similar <- rowSums(count_matrix[, similar_transitions, drop=FALSE])

# Sum flux and counts exclusively for DISSIMILAR pairs
counts_df$flux_Dissimilar <- rowSums(flux_matrix[, dissimilar_transitions, drop=FALSE])
counts_df$subs_Dissimilar <- rowSums(count_matrix[, dissimilar_transitions, drop=FALSE])

# ==========================================
# 4. RESHAPE TO LONG FORMAT & NORMALIZE

counts_long <- counts_df %>%
  select(branch, branch_type, clade, branch_length, 
         flux_Similar, flux_Dissimilar, subs_Similar, subs_Dissimilar) %>%
  pivot_longer(
    cols = starts_with("flux_") | starts_with("subs_"),
    names_to = c(".value", "similarity_group"),
    names_pattern = "(.*)_(.*)"   # Separates "flux" or "subs" from "Similar"/"Dissimilar"
  ) %>%
  filter(branch_length > 1e-5) %>%
  mutate(
    normalized_flux_by_length = flux / branch_length,
    normalized_flux_by_subs = ifelse(subs == 0, 0, flux / subs)
  )

# ==========================================
# 5. STATISTICAL TESTING (MIXED-EFFECTS MODEL)

counts_long$branch_type <- as.factor(counts_long$branch_type)
counts_long$similarity_group <- factor(counts_long$similarity_group, levels = c("Similar", "Dissimilar"))

# Main Model: Test for an interaction between branch type and mutation similarity
model <- lmer(normalized_flux_by_sub ~ branch_type * similarity_group + (1 | clade), 
              weights = branch_length, 
              data = counts_long)

summary(model)


Linear mixed model fit by REML. t-tests use Satterthwaite's method ['lmerModLmerTest']
Formula: normalized_flux_by_length ~ branch_type * similarity_group +      (1 | clade)
   Data: counts_long
Weights: branch_length

REML criterion at convergence: 2367.1

Scaled residuals: 
    Min      1Q  Median      3Q     Max 
-2.9625 -0.4443  0.0540  0.4451  7.4260 

Random effects:
 Groups   Name        Variance Std.Dev.
 clade    (Intercept) 1.561    1.249   
 Residual             2.426    1.558   
Number of obs: 280, groups:  clade, 4

Fixed effects:
                                        Estimate Std. Error      df t value Pr(>|t|)    
(Intercept)                               -8.825      1.759   6.012  -5.016   0.0024 ** 
branch_type1                               3.605      2.045 115.297   1.763   0.0805 .  
similarity_groupDissimilar                11.900      2.241 271.133   5.311 2.28e-07 ***
branch_type1:similarity_groupDissimilar   -5.936      2.801 271.133  -2.119   0.0350 *  
---
Signif. codes:  0 ‘***’ 0.001 ‘**’ 0.01 ‘*’ 0.05 ‘.’ 0.1 ‘ ’ 1

Correlation of Fixed Effects:
            (Intr) brnc_1 smlr_D
branch_typ1 -0.721              
smlrty_grpD -0.637  0.548       
brnch_t1:_D  0.509 -0.685 -0.800



