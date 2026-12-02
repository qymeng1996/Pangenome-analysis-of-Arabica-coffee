# Identify the genomic varitions through the comparative genomes

```sh
for i in /share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/*Chr.fa;
do

index=$(basename $i | sed 's/.Chr.fa//')

nucmer -t 100 --mum -c 100 -l 500 /share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/ET39_Chr.fa /share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/$i -p $index

delta-filter -i 95 -l 1000 -1 $index.delta > $index.delta.filter

show-snps -Clr -x 1  -T $index.delta.filter  > $index.delta.filterX.snps

python MUMmerSNPs2VCF.py $index.delta.filterX.snps $index.snps.vcf

bgzip $index.snps.vcf
tabix -p vcf $index.snps.vcf.gz

done


bcftools merge --threads 30 *gz > Variant.vcf


```

