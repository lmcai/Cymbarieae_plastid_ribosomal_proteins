# Identification of convergent evolution using CSUBST
Elevated rate of plastid ribosomal protein has been identified in three plant lineages including Cymbarieae (Orobanchaceae), the 50-kb Inversion clade of Papilionoideae (Fabaceae), and Geraniaceae. To test protein level convergent evolution of plastid ribosomal genes, we calculated the omegaC defined in [Fukushima & Pollock 2023](https://www.nature.com/articles/s41559-022-01932-7), which is implemented in [CSUBST](https://github.com/kfuku52/csubst).

Codon aligments from Tressel et al 2025 (50-kb Inversion clade) and Weng et al 2016 (Geraniaceae) were merged with our own data. Ther merged CDS was aligned with macse_v2.07, trimmed with clipkit, masked with cdskit, and used to build a gene tree using iqtree3. Then a list of foreground taxa were generated from the phylogeny using `tree_rooting_forgroud_setting.py`. Then we ran the following command to perform test of convergence using CSUBST. A bash file to complete all of these steps was provided in `csubst_commands.sh`.

```
csubst analyze --alignment_file gene.trimmed_masked.fas --rooted_tree_file gene.rooted.tre --foreground gene.foregound.txt --fg_exclude_wg no --fg_stem_only no --cutoff_stat 'OCNany2spe,3.0|omegaCany2spe,3.0' --max_arity 10 --threads 4
```

To identify convergently evolved sites, the following command was used:
```
RPL1_csubst % csubst site --alignment_file RPL1.trimmed_masked.fas --rooted_tree_file RPL1.rooted.tre --pdb besthit --cb_file csubst_cb_5.tsv --branch_id fg
```
