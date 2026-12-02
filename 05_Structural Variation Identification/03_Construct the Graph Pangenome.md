# Construct the Graph Pangenome

## Construct the Graph Pangenome

```
# 融合PAV，SNP和Indel

cat PAV.vcf | head -n 1000 | grep "^#" > Coffee.vcf

cat PAV.vcf SNP.vcf | grep -v "^#" | sort -k 1,1 -k 2,2n >> Coffee.vcf 

bgzip Coffee.vcf 
tabix -p vcf Coffee.vcf.gz



samtools faidx ET39_Chr.fa

# index
vg autoindex --workflow giraffe -r ET39_Chr.fa -v  Coffee.vcf.gz -p ET39 -t 100 

# transform the format
vg convert -t 100 -f --no-translation ET39.giraffe.gbz > ET39.gfa 
vg convert -t 100 -x --drop-haplotypes ET39.giraffe.gbz > ET39.xg
vg snarls  -t 100 ET39.graph.gbz > ET39.snarls



```

## Identify SV from HiFi reads

```sh
# Identify SV based on Graph Pangenome

index=$1

/share/home/qymeng24/Biosoft/ARM/vg-arm64 giraffe -p -t 128 -Z ET39.giraffe.gbz -d ET39.dist -m ET39.longread.withzip.min -b hifi -f /share/home/qymeng24/Coffee/HiFi/HiFiReads/$index.fq.gz > $index.gam; /share/home/qymeng24/Biosoft/ARM/vg-arm64 pack -t 128 -x ET39.giraffe.gbz -g $index.gam -o C01.pack -Q 5 ; rm -fr $index.gam ; /share/home/qymeng24/Biosoft/ARM/vg-arm64  call -t 128 ET39.giraffe.gbz -r ET39.snarls -k $index.pack -s $index > $index.vcf

ls *vcf > list 

jasmine  --output_genotypes threads=30 file_list=list out_file=Merge.vcf

cat Merge.vcf | grep -v "^#" | awk 'length($4) > 49 && length($5) = 1' | awk '$3="DEL"{print $0}' | sed 's/ /\t/g' | awk '$4!~/N/' > DEL.vcf
cat Merge.vcf | grep -v "^#" | awk 'length($4) = 1 && length($5) > 49' |awk '$3="INS"{print $0}' | sed 's/ /\t/g' | awk '$5!~/N/' > INS.vcf


cat Merge.vcf | head -n 1000 | grep "^#" > PAV.vcf 
cat DEL.vcf INS.vcf >> PAV.vcf 
bgzip PAV.vcf 
tabix -p vcf PAV.vcf.gz



# Identify SV based on Reference

index=$1
minimap2 -t 50 -ax map-hifi ../../../07_Haplotype/Haplotype/ET39_Chr.fa /share/home/qymeng24/Coffee/HiFi/HiFiReads/$index.fq.gz | samtools view -bhS -@ 50 -q 30 > $index.bam
samtools sort -@ 50 $index.bam -o $index.sorted.bam

sniffles --input $index.sorted.bam -t 50 --reference /share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/ET39_Chr.fa --snf $index.snf

sniffles --input sample1.snf sample2.snf ... sampleN.snf --vcf multisample.vcf

# Compare between two methods



```

## Identify SV from short reads

```sh
index=$1

vg giraffe -p -t 100 -Z /share/home/qymeng24/Coffee/Genome/DeNove/03_WGA/VCF/SV/VG/Constrct/All_Variant/All.giraffe.gbz -d /share/home/qymeng24/Coffee/Genome/DeNove/03_WGA/VCF/SV/VG/Constrct/All_Variant/All.dist -m /share/home/qymeng24/Coffee/Genome/DeNove/03_WGA/VCF/SV/VG/Constrct/All_Variant/All.min -f /share/home/xxgu24/QYM/FQ/${index}_1.fq.gz -f /share/home/xxgu24/QYM/FQ/${index}_2.fq.gz > $index.gam
vg pack -t 100 -x /share/home/qymeng24/Coffee/Genome/DeNove/03_WGA/VCF/SV/VG/Constrct/All_Variant/All.giraffe.gbz -g $index.gam -o $index.pack -Q 5 
rm -fr $index.gam

 vg  call -t 100 /share/home/qymeng24/Coffee/Genome/DeNove/03_WGA/VCF/SV/VG/Constrct/All_Variant/All.giraffe.gbz -r /share/home/qymeng24/Coffee/Genome/DeNove/03_WGA/VCF/SV/VG/Constrct/All_Variant/All.snarls -k $index.pack -s $index > $index.vcf
 
 
 # Compare SV btween VG and Reference
 
 
perl ~/Script/Change_SNPID.pl Merge.VG.vcf > VG.vcf
perl  ~/Script/Change_SNPID.pl Gatk.vcf  > NewSNP.vcf


vcftools --vcf VG.vcf --freq --out VG 
vcftools --vcf NewSNP.vcf--freq --out GATK


cat GATK.frq  | sed 's/:/\t/g' | awk '(length($5) = 1 && length($7) > 49 || (length($5) > 49  && length($7) =1)' | awk '{print $1"_"$2"\t"1-$6}' > GATK.FREQ

cat GATK.frq  | sed 's/:/\t/g' | awk 'length($5) = 1 && length($7)  =1' | awk '{print $1"_"$2"\t"1-$6}' > SNP.FREQ

cat VG.frq | sed 's/:/\t/g' |  awk '(length($5) = 1 && length($7) > 49 || (length($5) > 49  && length($7) =1)' | awk '{print $1"_"$2"\t"1-$6}' > VG.FREQ



perl Combine.pl VG.FREQ GATK.FREQ > VG_Ref_Variant.txt
 
perl Correct.pl  VG_Ref_Variant.txt VG.FREQ >  Result
  
 
```

## Script

```perl
cat Correct.pl
#!/usr/bin/env perl

use warnings;
use strict;

my %vg;
my %gatk;


open GATK,"$ARGV[0]" or die "can not open the file!\n";
while(<GATK>){
	chomp;
	my @arr = split /\t/;
	$gatk{$arr[0]} = $arr[1];
}




open VG,"$ARGV[1]" or die "can not open the file!\n";
while(<VG>){
	chomp;
	my @arr = split /\t/;
	if(exists $gatk{$arr[0]}){
		print "$arr[0]\t$arr[1]\tCorrect\n";
	}else{
		print "$_\n";
	}
}


close VG;
close GATK;











cat Combine.pl
#!/usr/bin/env perl

use warnings;
use strict;

my %vg;
my %gatk;

open VG,"$ARGV[0]" or die "can not open the file!\n";
while(<VG>){
	chomp;
	my @arr = split /\s+/;
	$vg{$arr[0]} = $arr[1];
}

open GATK,"$ARGV[1]" or die "can not open the file!\n";
while(<GATK>){
	chomp;
	my @arr = split /\s+/;
	$gatk{$arr[0]} = $arr[1];
}

foreach my $snp (keys %vg){
	if(exists $gatk{$snp}){
		print "$snp\t$vg{$snp}\tboth\n";
	}else{
		print "$snp\t$vg{$snp}\tvg\n";
	}
}

close VG;
close GATK;

```

