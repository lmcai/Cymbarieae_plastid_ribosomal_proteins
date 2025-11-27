# I. Amino acid composition shift

We assessed the potential shifts of AA composition in focal groups using the ancestral sequence reconstruction tool in IQTREE following these steps:

1. Make concatenated AA alignments using the following commands
```
~/Downloads/catfasta2phyml.pl -c -f *.fas >~/Downloads/CpRP.AA.fas
```

2. Using a reference species tree, reconstruct ancestral AA sequences in IQTREE. Here, the input tree is rooted, and each internal node is labeled so that it is easy to process these sequences in subsequent steps.
```
iqtree2 -s CpRP.AA.fas -asr -te Oro.pt.conc.trimmed.fasta.tre -redo
```

3. The above IQTREE command should generate a .state file, which can be processed with `AA_composition_summary.R` to filter for sites showing substitution in the focal group and then plotting a AA composition dotplot as output.

# II. Examine the correlation between GC content and AA composition shift

To test if AA usage in robisomal proteins can be explained by the genome/CDS GC content of the plastid, we applied Linear Mixed-Effects Model to see if the frequency of the most GC-rich codons, including "A" (83.3%), "P" (83.3%), "G" (83.3%), "R" (72.2%) can be explained by the GC content while account for the hierarchy structure of the phylogeny. The LMM formula is 
```
AA_freq ~ GC + (1 + GC | clade)
```
Run the R script `APGR_GC_corr.R` to perform the test on ribosomal proteins and all other plastid proteins, respectively.

# III. Quantify AA transition flux

To quantify the substitution between each AA pairs, we apply yhe python script `AA_flux.py` to the ancestral sequence reconstruction from step I above to count the pairwise AA subsitution within each focal clade of Cymbarieae, fast-evolving Silene, 50 kb-inversion Papilionoideae, and Geraniaceae. The positions of each substitution type can be identified by running `AA_flux_position.py`.
