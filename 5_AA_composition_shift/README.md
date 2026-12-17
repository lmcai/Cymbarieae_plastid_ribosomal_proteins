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

# II. Quantify AA transition flux

To quantify the substitution between each AA pairs, we apply yhe python script `AA_flux.py` to the ancestral sequence reconstruction from step I above to count the pairwise AA subsitution within each focal clade of Cymbarieae, fast-evolving Silene, 50 kb-inversion Papilionoideae, and Geraniaceae. The positions of each substitution type can be identified by running `AA_flux_position.py`.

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
