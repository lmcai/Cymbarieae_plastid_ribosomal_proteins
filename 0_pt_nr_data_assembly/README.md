# Plastid and nuclear data source

## I. Plastid CDS

Pleastid genome sequence and annotations were retreived from public dabases. See table S1 in the main text for source. CDS sequences from the GenBank files were extracted using `write_cds2_file.py`.

## II. Nuclear transcriptome assembly and CDS prediction

To retrieve nuclear data, transcriptome assemblies or RNA seq reads were downloaded from public repositories. See table 4 in the main text for source.

Raw RNA seq reads were assembled into transcripts using Trinity, from which CDS was predicted using TransDecoder:
```
#reads cleaning
trim_galore --paired R1.fastq.gz R2.fastq.gz --fastqc

#trinity assembly
Trinity --seqType fq --max_memory 40G --trimmomatic --left R1.cleaned.fq --right R2.cleaned.fq --CPU 8

#transdecoder to identify ORF
TransDecoder.LongOrfs -t test.trinity.fasta
TransDecoder.Predict -t transcripts.fasta
```

These predicted CDS were used to search for target genes, see `1_nr_ortho_curation` for details