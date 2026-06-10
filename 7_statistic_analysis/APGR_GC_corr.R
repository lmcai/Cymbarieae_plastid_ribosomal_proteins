# This script generates a 4-panel dot plot showing the relationship between
# GC content and the usage frequency of four GC-rich amino acids (A, P, G, R).

library(tidyverse)

##########################
#I. plot the data

# Read the data from the string
data_df <- read.csv('../5_AA_composition_shift/ribosomal_proteins_aa_frequency.csv', text = data_strin''g, header = TRUE, strip.white = TRUE)

# Data Transformation (Reshaping)
target_amino_acids <- c("A", "P", "G", "R")

long_df <- data_df %>%
  # Select columns needed for the plot: Species, GC, clade, and the four target AAs
  select(Species, GC, clade, all_of(target_amino_acids)) %>%
  # Reshape the data from wide to long format
  pivot_longer(
    cols = all_of(target_amino_acids), # The columns to pivot
    names_to = "AminoAcid",            # New column for the amino acid symbol
    values_to = "Frequency"            # New column for the frequency value
  ) %>%
  # Convert clade to a factor for discrete coloring
  mutate(clade = factor(clade))

# Create the Multi-Panel Dot Plot (ggplot2)
gc_plot <- ggplot(long_df, aes(x = GC, y = Frequency)) +
  # Add the scatter plot points
  geom_point(aes(color = clade), size = 1.5, alpha = 0.8) +
  # Add a trend line (Linear Model) for context, ignoring clade for the overall trend
  geom_smooth(method = "lm", se = TRUE, color = "gray30", linetype = "dashed", linewidth = 0.5) +
  
  # Separate into four panels based on the AminoAcid column
  # scales = "free_y" allows each panel to have its own Y-axis range, which is
  # often necessary when plotting different types of data/frequencies.
  facet_wrap(~ AminoAcid, scales = "free_y", ncol = 2) +
  
  # Apply professional styling and labels
  labs(
    title = "Amino Acid Frequency vs. Genomic GC Content",
    subtitle = "A, P, G, and R are encoded by codons with high GC content.",
    x = "Genomic GC Content (%)",
    y = "Amino Acid Usage Frequency (Proportion of Total Protein)",
    color = "Clade Code"
  ) +
  # Use a theme for clean presentation
  theme_bw() +
  # Further customization
  theme(
    plot.title = element_text(face = "bold", size = 16),
    strip.text = element_text(size = 14, face = "bold"), # Facet titles (A, P, G, R)
    axis.title = element_text(size = 12),
    legend.position = "bottom"
  ) +
  # Set the X-axis to cover a typical GC content range
  scale_x_continuous(limits = c(32.5, 47.5))

print(gc_plot)

########################################
#II. LMM test
library(lme4)
# lmerTest is used to get p-values for the fixed effects in LMMs
library(lmerTest) 
data_df=read.csv('../5_AA_composition_shift/other_proteins_aa_frequency.csv')
#consolidate back to phylogenetic groups
data_df$clade[data_df$clade=='2']='1'
data_df$clade[data_df$clade=='4']='3'
data_df$clade[data_df$clade=='6']='5'
data_df$clade[data_df$clade=='8']='7'

data_df <- data_df %>%
  mutate(
    clade = factor(clade),
    Species = factor(Species)
  )

# Define the Amino Acids and the function to run the LMM
target_amino_acids <- c("A", "P", "G", "R")
results_list <- list()

# LMM Formula: AA_freq ~ GC + (1 + GC | clade)
# This includes a random intercept (1) AND a random slope (GC) for each clade.
# This prevents the fixed effect (GC) from being inflated by between-clade differences.

for (aa in target_amino_acids) {
  formula <- as.formula(paste(aa, "~ GC + (1 + GC | clade)"))
  model <- lmer(formula, data = data_df)
  r_squared <- r.squaredGLMM(model)
  model_summary <- summary(model)
  gc_row <- model_summary$coefficients["GC", ]
  results_list[[aa]] <- data.frame(
    AminoAcid = aa,
    Estimate = gc_row["Estimate"],
    StdError = gc_row["Std. Error"],
    t_value = gc_row["t value"],
    p_value = gc_row["Pr(>|t|)"],
    R2_Marginal = r_squared[1], # Fixed effects only
    R2_Conditional = r_squared[2] # Fixed + Random effects
  )
}

# Combine and format results
results_df <- do.call(rbind, results_list)

# Add a significance column
results_df <- results_df %>%
  mutate(
    Significance = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    ),
    # Format numeric columns for cleaner output
    Estimate = format(Estimate, digits = 4, scientific = FALSE),
    R2_Marginal = round(R2_Marginal, 3),
    R2_Conditional = round(R2_Conditional, 3)
  )

# Output the results
cat("
======================================================================
Mixed-Effects Regression (LMM) with RANDOM SLOPES Results using lme4
GC Content vs. Amino Acid Frequency
======================================================================
Model Function: lmer
Model Family: Gaussian (Standard Linear Model)
Model Formula (for each AA): AA_Frequency ~ GC + (1 + GC | clade)

Note: The Random Slopes structure is the correct statistical method to eliminate 
artifactual correlations caused by confounding variables (Simpson's Paradox).

")

print(results_df)

cat("\n
Interpretation of R-squared:
- R2_Marginal (R²m): Variance explained by the fixed effect (GC content) alone.
- R2_Conditional (R²c): Variance explained by both the fixed effect (GC content) 
  and the random effects (clade differences in intercept and slope).

Interpretation of Estimate:
A positive Estimate means that as Genomic GC Content increases by 1%, the predicted
Amino Acid Frequency (proportion) increases by the value of the Estimate (e.g., 0.001).

Significance Codes: *** (p < 0.001), ** (p < 0.01), * (p < 0.05)
")


##############
#RIbosomal proteins
AminoAcid    Estimate     StdError    t_value    p_value R2_Marginal R2_Conditional
A         A  0.00119515 0.0005354505  2.2320480 0.08943273       0.026          0.407
P         P -0.00009314 0.0001581189 -0.5890459 0.56112305       0.004          0.354
G         G -0.00068163 0.0003558352 -1.9155798 0.21880916       0.031          0.692
R         R  0.00020895 0.0002797234  0.7470004 0.45735643       0.010          0.116
  Significance
A            
P             
G             
R             

###############
#Other proteins
  AminoAcid  Estimate     StdError  t_value      p_value R2_Marginal R2_Conditional
A         A 0.0019658 0.0005762805 3.411264 9.862267e-03       0.202          0.870
P         P 0.0007313 0.0001139731 6.416028 4.427518e-09       0.489          0.831
G         G 0.0018581 0.0006980446 2.661920 1.109331e-02       0.116          0.877
R         R 0.0004249 0.0002346415 1.810932 9.890819e-02       0.048          0.250
  Significance
A           **
P          ***
G            *
R             