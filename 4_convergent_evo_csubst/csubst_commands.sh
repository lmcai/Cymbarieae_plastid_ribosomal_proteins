#create combined fasta sequence
mkdir $1_csubst
cd $1_csubst
cat /Users/limingcai/Downloads/Alignments_For_Liming/Fabaceae/Nuclear_Genes_sp_name/$1.rename.fasta /Users/limingcai/Downloads/Alignments_For_Liming/Geraniaceae/Nuclear_Genes/tp_NuCpRP_$1*.phy.fasta /Users/limingcai/Library/CloudStorage/Dropbox/Cymbarieae_RNA_editing/5_Nuclear_seq/$1.cds.cleaned.fas >$1.OroFabGer.fas

#create codon alignment
java -jar ../macse_v2.07.jar -prog alignSequences -seq $1.OroFabGer.fas 
sed -i '' 's/!/N/g' $1.OroFabGer_NT.fas 
sed -i '' 's/(//g' $1.OroFabGer_NT.fas 
sed -i '' 's/)//g' $1.OroFabGer_NT.fas 

#clean alignment
#remove aa sites with >0.8 gap
clipkit $1.OroFabGer_AA.fas -o $1.OroFabGer_AA.trimmed.fas -m gappy
#back trim the codon aln
cdskit backtrim --seqfile $1.OroFabGer_NT.fas --trimmed_aa_aln $1.OroFabGer_AA.trimmed.fas --outfile $1.OroFabGer_NT.trimmed.fas
#mask stop codons and ambiguous codons
cdskit mask --codontable 1 -s $1.OroFabGer_NT.trimmed.fas -o $1.trimmed_masked.fas

#build phylogeny
####iqtree -s $1.trimmed_masked.fas

#reroot the phylogeny, label foregrounds, and generate a colored pdf of phylogeny
####python /Users/limingcai/Downloads/tree_rooting_forgroud_setting.py $1.trimmed_masked.fas.treefile


#csubst analysis
####csubst analyze --alignment_file $1.trimmed_masked.fas --rooted_tree_file $1.rooted.tre --foreground $1.foregound.txt --fg_exclude_wg no --fg_stem_only no --cutoff_stat 'OCNany2spe,3.0|omegaCany2spe,3.0' --max_arity 10 --threads 4

cd /Users/limingcai/Downloads/
