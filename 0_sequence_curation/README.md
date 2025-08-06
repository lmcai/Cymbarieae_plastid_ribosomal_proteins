# Plastid and nuclear data source

## Plastid

Pleastid genome sequence and annotations were retreived from public dabases. See table S1 for details.

## Transcriptome assembly

To retrieve nuclear data from some species, RNA seq reads were downloaded from NCBI SRA and assembled using the following pipeline:

```
#reads cleaning
trim_galore --paired R1.fastq.gz R2.fastq.gz --fastqc

#trinity assembly
Trinity --seqType fq --max_memory 40G --trimmomatic --left R1.cleaned.fq --right R2.cleaned.fq --CPU 8

#transdecoder to identify ORF
TransDecoder.LongOrfs -t test.trinity.fasta
TransDecoder.Predict -t transcripts.fasta
```

