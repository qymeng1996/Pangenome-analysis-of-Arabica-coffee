# Flagger

## 01 HiFi Reads Map

```shell
#!/bin/bash

input=Blm

module purge 
module load arm/minimap2/2.28 
module load arm/samtools/1.21 


mkdir $input && cd $input

cat ~/Coffee/Genome/DeNove/00_Ref/$input.Hap1.Chr.fa.fai | cut -f 1 | while read chr; do echo ">Hap1.$chr"; samtools faidx ~/Coffee/Genome/DeNove/00_Ref/$input.Hap1.Chr.fa $chr | grep -v ">" ; done > $input.Hap1.fa

samtools faidx $input.Hap1.fa
cat  $input.Hap1.fa.fai  | awk '{print $1"\t0\t"$2}' | grep c > Hap1.subCC.bed 
cat  $input.Hap1.fa.fai  | awk '{print $1"\t0\t"$2}' | grep e > Hap1.subEE.bed 


cat ~/Coffee/Genome/DeNove/00_Ref/$input.Hap2.Chr.fa.fai | cut -f 1 | while read chr; do echo ">Hap2.$chr"; samtools faidx ~/Coffee/Genome/DeNove/00_Ref/$input.Hap2.Chr.fa $chr | grep -v ">" ; done > $input.Hap2.fa

samtools faidx $input.Hap2.fa
cat  $input.Hap2.fa.fai  | awk '{print $1"\t0\t"$2}' | grep c > Hap2.subCC.bed 
cat  $input.Hap2.fa.fai  | awk '{print $1"\t0\t"$2}' | grep e > Hap2.subEE.bed


minimap2 -t 100 -ax map-pb --secondary=no $input.Hap1.fa ~/Coffee/HiFi/HiFiReads/$input.fq.gz | samtools view -bt $input.Hap1.fa.fai > $input.Hap1.bam ; samtools sort  -@ 100  $input.Hap1.bam -o  $input.Hap1.sorted.bam
rm -fr $input.Hap1.bam
samtools index $input.Hap1.sorted.bam
samtools calmd -@ 100 -b $input.Hap1.sorted.bam $input.Hap1.fa > $input.Hap1.sorted.md.bam; samtools index $input.Hap1.sorted.md.bam
rm -fr $input.Hap1.sorted.bam
samtools view -@ 100 -bhS  $input.Hap1.sorted.md.bam Hap1.Chr1c Hap1.Chr2c Hap1.Chr3c Hap1.Chr4c Hap1.Chr5c Hap1.Chr6c Hap1.Chr7c Hap1.Chr8c Hap1.Chr9c Hap1.Chr10c Hap1.Chr11c > $input.Hap1.subCC.sorted.md.bam; samtools index $input.Hap1.subCC.sorted.md.bam
samtools view -@ 100 -bhS  $input.Hap1.sorted.md.bam Hap1.Chr1e Hap1.Chr2e Hap1.Chr3e Hap1.Chr4e Hap1.Chr5e Hap1.Chr6e Hap1.Chr7e Hap1.Chr8e Hap1.Chr9e Hap1.Chr10e Hap1.Chr11e > $input.Hap1.subEE.sorted.md.bam; samtools index $input.Hap1.subEE.sorted.md.bam
rm -fr $input.Hap1.sorted.md.bam


minimap2 -t 100 -ax map-pb --secondary=no $input.Hap2.fa ~/Coffee/HiFi/HiFiReads/$input.fq.gz | samtools view -bt $input.Hap2.fa.fai > $input.Hap2.bam ; samtools sort  -@ 100  $input.Hap2.bam -o  $input.Hap2.sorted.bam
rm -fr $input.Hap2.bam
samtools index $input.Hap2.sorted.bam
samtools calmd -@ 100 -b $input.Hap2.sorted.bam $input.Hap2.fa > $input.Hap2.sorted.md.bam; samtools index $input.Hap2.sorted.md.bam
rm -fr $input.Hap2.sorted.bam
samtools view -@ 100 -bhS  $input.Hap2.sorted.md.bam Hap2.Chr1c Hap2.Chr2c Hap2.Chr3c Hap2.Chr4c Hap2.Chr5c Hap2.Chr6c Hap2.Chr7c Hap2.Chr8c Hap2.Chr9c Hap2.Chr10c Hap2.Chr11c > $input.Hap2.subCC.sorted.md.bam; samtools index $input.Hap2.subCC.sorted.md.bam
samtools view -@ 100 -bhS  $input.Hap2.sorted.md.bam Hap2.Chr1e Hap2.Chr2e Hap2.Chr3e Hap2.Chr4e Hap2.Chr5e Hap2.Chr6e Hap2.Chr7e Hap2.Chr8e Hap2.Chr9e Hap2.Chr10e Hap2.Chr11e > $input.Hap2.subEE.sorted.md.bam; samtools index $input.Hap2.subEE.sorted.md.bam
rm -fr $input.Hap2.sorted.md.bam


echo "{" > Hap1.subCC.anntations_path.json
echo \"whole_genome\" : \"`pwd`/Hap1.subCC.bed\" >> Hap1.subCC.anntations_path.json
echo "}" >> Hap1.subCC.anntations_path.json

echo "{" > Hap1.subEE.anntations_path.json
echo \"whole_genome\" : \"`pwd`/Hap1.subEE.bed\" >> Hap1.subEE.anntations_path.json
echo "}" >> Hap1.subEE.anntations_path.json

echo "{" > Hap2.subCC.anntations_path.json
echo \"whole_genome\" : \"`pwd`/Hap2.subCC.bed\" >> Hap2.subCC.anntations_path.json
echo "}" >> Hap2.subCC.anntations_path.json

echo "{" > Hap2.subEE.anntations_path.json
echo \"whole_genome\" : \"`pwd`/Hap2.subEE.bed\" >> Hap2.subEE.anntations_path.json
echo "}" >> Hap2.subEE.anntations_path.json


```

## 02 Flagger评估

```shell
#!/bin/bash

input=Blm

singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif  bam2cov --bam $input.Hap1.subCC.sorted.md.bam  --output $input.Hap1.subCC.coverage_file.cov.gz   --annotationJson Hap1.subCC.anntations_path.json --threads 20 --baselineAnnotation whole_genome

singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif  bam2cov --bam $input.Hap1.subEE.sorted.md.bam  --output $input.Hap1.subEE.coverage_file.cov.gz   --annotationJson Hap1.subEE.anntations_path.json --threads 20 --baselineAnnotation whole_genome





singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif  bam2cov --bam $input.Hap2.subCC.sorted.md.bam  --output $input.Hap2.subCC.coverage_file.cov.gz   --annotationJson Hap2.subCC.anntations_path.json --threads 20 --baselineAnnotation whole_genome
singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif  bam2cov --bam $input.Hap2.subEE.sorted.md.bam  --output $input.Hap2.subEE.coverage_file.cov.gz   --annotationJson Hap2.subEE.anntations_path.json --threads 20 --baselineAnnotation whole_genome




mkdir Hap1.subCC Hap1.subEE Hap2.subCC Hap2.subEE

singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif hmm_flagger --input $input.Hap1.subCC.coverage_file.cov.gz --outputDir Hap1.subCC --alphaTsv /home/programs/config/alpha_optimum_trunc_exp_gaussian_w_4000_n_50.tsv  --labelNames Err,Dup,Hap,Col --threads 20
singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif hmm_flagger --input $input.Hap2.subEE.coverage_file.cov.gz --outputDir Hap2.subEE --alphaTsv /home/programs/config/alpha_optimum_trunc_exp_gaussian_w_4000_n_50.tsv  --labelNames Err,Dup,Hap,Col --threads 20



singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif hmm_flagger --input $input.Hap2.subCC.coverage_file.cov.gz --outputDir Hap2.subCC --alphaTsv /home/programs/config/alpha_optimum_trunc_exp_gaussian_w_4000_n_50.tsv  --labelNames Err,Dup,Hap,Col --threads 20
singularity exec -B /share/home/qymeng24/Coffee/Genome/DeNove/02_Assessment/06_switch_Err/Round1/$input ~/Biosoft/X86/flagger.sif hmm_flagger --input $input.Hap1.subEE.coverage_file.cov.gz --outputDir Hap1.subEE --alphaTsv /home/programs/config/alpha_optimum_trunc_exp_gaussian_w_4000_n_50.tsv  --labelNames Err,Dup,Hap,Col --threads 20
```



