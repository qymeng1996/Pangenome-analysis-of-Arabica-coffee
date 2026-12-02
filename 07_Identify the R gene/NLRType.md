# Identify subtype of R gene

```sh
orthofind -t 100 -f R

perl  Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.pl Orthogroups.txt  | sed 's/://' > Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.txt 

cat Ramdon_Gene_For_PhylogeneticsAnalysis.txt | while read id; do arr=($id); echo ">${arr[0]}"; samtools faidx NLR.fasta ${arr[1]} | grep -v ">" ; done > NLRGene_ForPhylogeneticsAnalysis.fa





cat Public_NLR.txt | awk '{print ">"$1"\n"$2}' > Public.NLR.fa

# 多序列比对，序列对齐

mafft --auto Public.NLR.fa > Public.NLR.fasta

# 构建hmm文件

hmmbuild Public.NLR.hmm Public.NLR.fasta

# 检索序列

hmmsearch  --domtblout Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.hmm.result  Public.NLR.hmm  NLRGene_ForPhylogeneticsAnalysis.fa



cat Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.hmm.result|  grep  -v "^#" | awk '{print $1"\t"$20"\t"$21}' > Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.hmm.Region

cat NLR.hmm.result |  grep  -v "^#" | awk '{print $1"\t"$20"\t"$21}' > NLR.hmm.Region
 
python extract_longest_region.py  Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.hmm.Region  > Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.hmm.Longest

python extract_longest_region.py  NLR.hmm.Region > NLR.hmm.Longest
 
cat Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.hmm.Longest | while read id; do arr=($id); echo ">${arr[0]}"; samtools faidx Ramdon_Select_OneGene_for_PhylogeneticsAnalysis.fa ${arr[0]}:${arr[1]}-${arr[2]} | grep -v ">" ; done > Phylogenetic/Pan.fa


cat Public.NLR.fa >>  Phylogenetic/Pan.fa  
mafft --auto Pan.fa > Pan.aln

iqtree -s  Pan.aln -T 128 -B 1000


```

