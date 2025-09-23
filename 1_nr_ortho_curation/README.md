# Nuclear-encoded plastid-targeted proteins curation

We collected transcriptomes and genomes from public databases and retrieved three types of proteins to investigate their molecular evolution: Nuclear-encoded plastid-targeted ribosomal protein, Nuclear-encoded cytosol-targeted ribosomal protein, Nuclear-encoded plastid-targeted other protein following [Tressel et al (2025)](https://www.sciencedirect.com/science/article/pii/S1055790324002732).

## Ortholog curation

1. First, apply BLASTX to retrieve candidate homolog and perform a quick alignment and phylogeny for each gene:
```
#example bash file
blastx -query $1.cds.ref.fas -db prot_db -out $1.blast.out -outfmt 6 -evalue 1e-20 -num_threads 1
python extract_blast_hits.py $1.blast.out
cat $1.pep.ref.fas $1.oro.pep.fas >$1.raw.pep.fas
cat $1.cds.ref.fas $1.oro.cds.fas >$1.raw.cds.fas
mafft $1.raw.pep.fas >$1.pep.aln1.fas
perl ../../programs/pal2nal.v14/pal2nal.pl $1.pep.aln1.fas $1.raw.cds.fas -output fasta >$1.cds.aln1.fas
iqtree3 -s $1.cds.aln1.fas -B 1000

#reorder alignment for curation
module load python/3.8
python ../../programs/PhyloHerb/phyloherb.py -m order -t $1.cds.aln1.fas.treefile -i ./ -o ./ -suffix $1.cds.aln1.fas
#check out the $1.cds.aln1.ordered.fas
```

2. Remove N-terminal pep sequence in plastid-targeted genes. 

N-terminal targeting peptides were identified using the webserver of TargetP-2.0 (https://services.healthtech.dtu.dk/services/TargetP-2.0/). This will generate a gff3 file with the cleavage site (CS) reported.

To remove these peptides from alignments, apply the python script `n-terminal_pp_removal.py`. This will result in *.cleaned.fas for downstream analyses.

3. Generating final clean codon alignments for molecular evolutionary analyses. These sequences do not contain N-terminal pep seq (see above). Then, using the phylogeny from the first step, non-homologous/fragmented sequences were removed manually.


## Molecular evolution
