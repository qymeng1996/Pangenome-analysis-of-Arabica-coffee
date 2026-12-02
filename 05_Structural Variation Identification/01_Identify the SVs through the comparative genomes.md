# Identify the SVs through the comparative genomes

## SVIM-asm

```sh
# SubCC


ref=/share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/ET39_SubCC.fa 

for i in /share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/*.SubCC.fa;
do

index=$(basename $i | sed 's/.SubCC.fa//')

minimap2 -t 100 -ax asm5 --cs -r2k $ref $i | samtools view -bhS -@ 100  > $index.bam
samtools sort -@ 100 -o $index.sorted.bam  $index.bam
samtools index $index.sorted.bam
rm -fr $index.bam
svim-asm haploid $index $index.sorted.bam $ref

done


# SubEE


ref=/share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/ET39_SubEE.fa 

for i in /share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/*.SubEE.fa;
do

index=$(basename $i | sed 's/.SubEE.fa//')

minimap2 -t 100 -ax asm5 --cs -r2k $ref $i | samtools view -bhS -@ 100  > $index.bam
samtools sort -@ 100 -o $index.sorted.bam  $index.bam
samtools index $index.sorted.bam
rm -fr $index.bam
svim-asm haploid $index $index.sorted.bam $ref

done


```

# Jasmine

```sh
ls *vcf > list

jasmine  --output_genotypes threads=30 file_list=list out_file=Merge.vcf

cat Merge.vcf | grep -v "^#" | grep "DEL" | awk '$3="DEL"{print $0}' | sed 's/ /\t/g' | awk '$4!~/N/' > DEL.vcf
cat Merge.vcf | grep -v "^#" | grep "INS" | awk '$3="INS"{print $0}' | sed 's/ /\t/g' | awk '$5!~/N/' > INS.vcf
cat Merge.vcf | grep -v "^#" | grep "DUP" | awk '$3="DUP"{print $0}' | sed 's/ /\t/g'> DUP.vcf
cat Merge.vcf | grep -v "^#" | grep "INV" | awk '$3="INV"{print $0}' | sed 's/ /\t/g'> INV.vcf


cat Merge.vcf | head -n 100 | grep "^#" > SV.vcf 

cat DEL.vcf INS.vcf DUP.vcf INV.vcf | sort -k 1,1 -k 2,2n >> SV.vcf 

perl Change_GT.pl SV.vcf > NewSV.vcf


```

## Script

```perl
#cat Change_GT.pl
#!/usr/bin/env perl

use warnings;
use strict;

open F,"$ARGV[0]" or die "can not open the fiel!\n";
while(<F>){
	chomp;
	my @arr = split /\t/;
	my $size = @arr;
	if (/^#/){
		print "$_\n";
	}else{

		print "$arr[0]\t$arr[1]\t$arr[2]\t$arr[3]\t$arr[4]\t$arr[5]\t$arr[6]\t$arr[7]\tGT";
		for(my $i = 9; $i < $size; $i++){
			if($arr[$i] =~ /1\/1/){
				print "\t1/1";
			}else{
				print "\t0/0";
			}
		}
		print "\n";
	}

}


close F;

```

