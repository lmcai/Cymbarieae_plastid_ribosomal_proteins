# I. Amino acid composition shift

We assessed the potential shifts of AA composition in focal groups using the ancestral sequence reconstruction tool in IQTREE following these steps:

1. Make concatenated AA alignments using the following commands
```
~/Downloads/catfasta2phyml.pl -c -f *.fas >~/Downloads/CpRP.AA.fas
```

2. Using a reference species tree, reconstruct ancestral AA sequences in IQTREE. Here, the input tree is rooted, and each internal node is labeled so that it is easy to process these sequences in subsequent steps.
```
iqtree3 -s CpRP.AA.fas -asr -te Oro.pt.conc.trimmed.fasta.tre -redo
```

3. The above IQTREE command should generate a .state file, which can be processed with `AA_composition_summary.R` to filter for sites showing substitution in the focal group and then plotting a AA composition dotplot as output.

# II. Quantify AA transition flux under a non-stationary process in Bio++

To quantify the substitution between each AA pairs, we fit maximum likelihood AA frequencies for the foreground and background clades. We need the AA substitution matrix, a non-stationary model for AA frequency, and a tree to do this:

1. The AA substitution matrix was inferred in IQTREE ModelFinder, restricted to models that can be recognized by Bio++ bpp in the next step

```
#Cymbariceae
iqtree3 -s CpRP.Cymbarineae.aa.fasta -st AA \
        -te CpRP.Cymbarieae.labeled.tre \
        -m MF -mset LG,WAG,JTT,Dayhoff,cpREV,Q.plant,Q.pfam,JTTDCMut,VT \
        -mrate G -cmax 4 \
        -keep-ident -nt 4 -pre CpRP.Cymbarieae.aa.MF

#Fabaceae
iqtree3 -s CpRP.Fabaceae_filtered.aa.fasta -st AA \
        -te CpRP.Fabaceae_filtered.labeled.tre \
        -m MF -mset LG,WAG,JTT,Dayhoff,cpREV,Q.plant,Q.pfam,JTTDCMut,VT \
        -mrate G -cmax 4 \
        -keep-ident -nt 4 -pre CpRP.Fabaceae_filtered.aa.MF

#Geraniaceae
iqtree3 -s CpRP.Geranium.aa.fasta -st AA \
        -te CpRP.Geranium.labeled.tre \
        -m MF -mset LG,WAG,JTT,Dayhoff,cpREV,Q.plant,Q.pfam,JTTDCMut,VT \
        -mrate G -cmax 4 \
        -keep-ident -nt 4 -pre CpRP.Geranium.aa.MF

#Silene
iqtree3 -s CpRP.Silene.cds.translated.fasta -st AA \
        -te CpRP.Silene.cds.fas.labeled.tre \
        -m MF -mset LG,WAG,JTT,Dayhoff,cpREV,Q.plant,Q.pfam,JTTDCMut,VT \
        -mrate G -cmax 4 \
        -keep-ident -nt 4 -pre CpRP.Silene.aa.MF
```

The most useful output is the *.iqtree file, which contains model parameters. This is stored under the `/data`.

2. Fit a non-stationary model in Bio++ bpp

The input include the AA alignment, the species tree (with definition of foreground/background clades), the best subsituion model (name only, no parameters). The control file is `bpp_nonstat.bpp`. We also ran a stationary model to use likelihood ratio test for model comparison. To run the model, type
```
bppml param=bppml_nonstat.bpp  
bppml param=bppml_stat.bpp
```
The bppml control file for each lineage can be found under `bppml_control_files`. The estimates for the stationary model can be found in `/data/res_stat`. The estimates for the non-stationary model can be found in `/data/res_nonstat`.

The model test results are as follows, with non-stationary model being the better fit:

| Clade | Matrix | lnL (stationary) | lnL (non-stationary) | ΔlnL | 2ΔlnL | df | P | π_K/π_R (background) | π_K/π_R (relaxed) |
|---|---|---|---|---|---|---|---|---|---|
| Cymbarieae | JTT | −22902.726 | −22881.166 | 21.560 | 43.120 | 19 | 1.25 × 10⁻³ | 0.998 | 1.322 |
| Fabaceae | Q.PLANT | −12181.423 | −12124.142 | 57.281 | 114.562 | 19 | 1.14 × 10⁻¹⁵ | 0.749 | 2.900 |
| Geranium | JTT | −31461.395 | −31371.324 | 90.071 | 180.142 | 19 | 2.90 × 10⁻²⁸ | 0.752 | 1.549 |
| Silene | JTT | −10029.668 | −10007.603 | 22.066 | 44.131 | 19 | 9.06 × 10⁻⁴ | 0.803 | 1.059 |

3. Infer substitutions from non-stationary model in Map-NH

Map-NH take in the AA alignment, the species tree, and the non-stationary frequencies and exchangabilities from bppml. Then inferr subsitutions on each branch of the species tree. To run Map-NH,
```
mapnh param=mapnh_sites.bpp
```
This will generate substitution inference per site per branch, then 380 files for each type of AA substitution. The mapnh direct output for each plant lineage is stored in `/data/res_mapnh/`

To extract substitutions from the posterior distribution inferred by Map-NH to generate a plot like Fig, 3. We use the python script 

```
python3 mapnh_to_tsv.py \
  --counts  res_mapnh/sites/CpRP.Cymbarieae \
  --id-tree CpRP.Cymbarieae.ids.nhx \
  --tree    CpRP.Cymbarieae.labeled.tre \
  --focal   Cymbarieae \
  --out     CpRP.Cymbarieae.sub_counts.tsv
```

This will generate one tsv file that sums up all substitutions for all branches in the focal clade. Those tsv files can be found under `result/*.sub_counts.tsv`

```

4. Reconstruct ancestral sequences from non-stationary model using `bppancestor`

The inputs include AA alignment of extant taxa, bppml output parameters and annotated phylogeny. The control file is available in `../bppml_control_files/bppancestor_nonstat.*.bpp`

To run the program, type:
```
bppancestor param=bppancestor_nonstat.bpp
```
This will output reconstructed ancestral sequences for each node in fasta format. `bppancestor` annoyingly rename all internal nodes with numbers, but the node ID can be retrieved from the newick tree it outputs.

****************************************************
*This is an analyses in the initial submission to generate Fig.3,
*but removed in the revised version. Archival purpose onlyl.
*We applied the python script `AA_flux.py` to the ancestral 
*sequence reconstruction from step I above to count the pairwise 
*AA subsitution within each focal clade of Cymbarieae, fast-evolving 
*Silene, 50 kb-inversion Papilionoideae, and Geraniaceae. The positions 
*of each substitution type can be identified by running `AA_flux_position.py`.
****************************************************
```
# III. Codon mutation spectrum

Using a reference species tree, reconstruct ancestral codon sequences in IQTREE. Here, the input tree is rooted, and each internal node is labeled so that it is easy to process these sequences in subsequent steps.
```
iqtree3 -s CpRP.cds.fas -st CODON11 -te Oro.pt.conc.trimmed.fasta.tre -asr
```
Then use `AG_flux.py` to count 

```
python /Users/limingcai/Downloads/AG_flux.py --state result/CpRP.Cymbarieae.codon.state --tree data/CpRP.Cymbarieae.labeled.tre --aln data/CpRP.Cymbarieae.codon.fas --ancestor Orobanchaceae --clade-root Cymbarieae --out CpRP.Cymbarieae.AG_flux

python /Users/limingcai/Downloads/AG_flux.py --state result/CpRP.Fabaceae.codon.state  --tree data/CpRP.Fabaceae_filtered.labeled.tre  --aln data/CpRP.Fabaceae_filtered.cds.fas --ancestor papilionoideae --clade-root node11 --out CpRP.Fabaceae.AG_flux

python /Users/limingcai/Downloads/AG_flux.py --state result/CpRP.Geraniaceae.codon.state  --tree data/CpRP.Geranium.labeled.tre  --aln data/CpRP.Geranium.cds.fas --ancestor eurosids --clade-root Geranium --out CpRP.Geraium.AG_flux

python /Users/limingcai/Downloads/AG_flux.py --state result/CpRP.Silene.codon.state --tree data/CpRP.Silene.cds.fas.labeled.tre  --aln data/CpRP.Silene.cds.fas --ancestor silene --clade-root silene_fast --out CpRP.Silene.AG_flux
```
