# Cymbarieae_plastid_ribosomal_proteins

This repository contains bioinformatic pipelines and commands to generate the results in the following research article:

Arnav Chaudhari, Palash Sethi, Yvemirca Vilbrun, Juannan Zhou, Liming Cai. **Synthesis cost is a hidden driver of convergent amino acid composition in plastid ribosomal proteins**. bioxiv (https://doi.org/10.64898/2026.08.25.747160)

Reach out to Liming Cai (daybreak.chua@gmail.com) if you have any questions.

Content:
- 0_pt_nr_data_assembly: Command used to extact ortholog sequences from plastid
- 1_nr_ortho_curation: Command used to extact ortholog sequences from plastid nuclear transcriptomes and remove N-terminal peptides
- 2_pt_RNA_editing_prediction: Predict C-to-U editing in the plastid genome using PREPACT and process the output to mask predicted sites
- 3_molecular_evo: Infer dN/dS ration using CODEML and RELAX analysis using HYPHY
- 4_convergent_evo_csubst: Testing convergent site subsitution using CSUBST
- 5_AA_composition_shift: Characterize convergent AA usage shift
- 6_ddG_analysis: Estimating changes in protein folding stability using ELASPIC2
- 7_statistic_analysis: Statistical hypothesis testing 

See readme file within each subdirectory for details
