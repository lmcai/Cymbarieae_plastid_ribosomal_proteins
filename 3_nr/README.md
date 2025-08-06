# Nuclear-encoded plastid-targeted proteins

We collected transcriptomes and genomes from public databases and retrieved three types of proteins to investigate their molecular evolution: Nuclear-encoded plastid-targeted ribosomal protein, Nuclear-encoded cytosol-targeted ribosomal protein, Nuclear-encoded plastid-targeted other protein following [Tressel et al (2025)](https://www.sciencedirect.com/science/article/pii/S1055790324002732).

## Transcriptome assembly

For some species, RNA seq reads were downloaded from NCBI SRA and assembled using the following pipeline:

```
#reads cleaning
trim_galore --paired R1.fastq.gz R2.fastq.gz --fastqc

#trinity assembly
Trinity --seqType fq --max_memory 40G --trimmomatic --left R1.cleaned.fq --right R2.cleaned.fq --CPU 8

#transdecoder to identify ORF
TransDecoder.LongOrfs -t test.trinity.fasta
TransDecoder.Predict -t transcripts.fasta
```

## Ortholog curation

1. First, apply BLASTX to retrieve candidate homolog and perform a quick alignment and phylogeny for each gene:
```
#example for PSRP-1
makeblastdb -in all.pep.cdhit99.fas -dbtype prot -out prot_db
blastx -query PSRP-1.ref.fas -db prot_db -out PSRP-1.blast.out -outfmt 6 -evalue 1e-20 -num_threads 1
python extract_blast_hits.py PSRP-1.blast.out
cat PSRP-1.ref.fas PSRP-1.oro.fas >PSRP-1.pep.combined.fas
mafft PSRP-1.pep.combined.fas >PSRP-1.aln1.fas
pal2nal PSRP-1.aln1.fas PSRP-1.cds.combined.fas >PSRP-1.cds.aln1.fas
iqtree3 -s PSRP-1.cds.aln1.fas -B 1000
```

2. Remove N-terminal pep sequence in plastid-targeted genes. 

N-terminal targeting peptides were identified using the webserver of TargetP-2.0 (https://services.healthtech.dtu.dk/services/TargetP-2.0/). This will generate a gff3 file with the cleavage site (CS) reported.

To remove these peptides from alignments, apply the python script `n-terminal_pp_removal.py`. This will result in *.trimmed.fas for downstream analyses.

3. Generating final clean codon alignments for molecular evolutionary analyses. These sequences do not contain N-terminal pep seq (see above). Then, using the phylogeny from the first step, non-homologous/fragmented sequences were removed manually.


## Molecular evolution