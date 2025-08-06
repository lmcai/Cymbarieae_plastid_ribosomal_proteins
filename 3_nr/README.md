# Nuclear-encoded plastid-targeted proteins

We collected transcriptomes and genomes from public databases and retrieved three types of proteins to investigate their molecular evolution: Nuclear-encoded plastid-targeted ribosomal protein, Nuclear-encoded cytosol-targeted ribosomal protein, Nuclear-encoded plastid-targeted other protein following Tressel et al (2025).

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













