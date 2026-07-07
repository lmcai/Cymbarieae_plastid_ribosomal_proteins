# I. Examine the correlation between GC content and AA composition shift

To test if AA usage in robisomal proteins can be explained by the genome/CDS GC content of the plastid, we applied Linear Mixed-Effects Model to see if the frequency of the most GC-rich codons, including "A" (83.3%), "P" (83.3%), "G" (83.3%), "R" (72.2%) can be explained by the GC content while account for the hierarchy structure of the phylogeny. The LMM formula is 
```
AA_freq ~ GC + (1 + GC | clade)
```
Run the R script `APGR_GC_corr.R` to perform the test on ribosomal proteins and all other plastid proteins, respectively.

# II. Test the destabilization effects of mutations

Use the R script `ELASPIC_prot_stability_stat_analysis.R` to evaluate if R2K and M2I/L/V significantly reduce protein folding stability based on ELASPIC2 prediction results

# III. Test cost-saving effect in conserved vs non-conserved substitutions

Use the R script `synthesis_cost_LMM.R` to test for net synthesis cost in conserved vs non-conserved substitutions.