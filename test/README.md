# Amino acid composition shift

We assessed the potential shifts of AA composition in focal groups using the ancestral sequence reconstruction tool in IQTREE following these steps:

1. Make concatenated AA alignments using the following commands
```
~/Downloads/catfasta2phyml.pl -c -f *.fas >~/Downloads/CpRP.AA.fas
```

2. Using a reference species tree, reconstruct ancestral AA sequences in IQTREE. Here, the input tree can be rooted, and the node labels of key nodes should be added so that it is easy to process these sequences in subsequent steps.
```
iqtree2 -s CpRP.AA.fas -asr -te Oro.pt.conc.trimmed.fasta.tre -redo
```

3. The above IQTREE command should generate a .state file, which can be processed with `AA_composition_summary.R` to filter for sites showing substitution in the focal group and then plotting a AA composition dotplot as output.