# Denove Assembly Coffee genome 

## 1 Denovo assembly coffee genome with Hifiasm assembler

To assemble the  coffee haplotype-resolved genomes with highly completement, two rounds of assemble analysis were used in this study. In the first round, the hifi data for each coffee accession was used to de nono assembly via HiFiasm (v0.25.0) with default parameter, and the **homozygous read coverage threshold** was calculated. In the second round, we denove assembly coffee genome with hifi and hi-c data via hifiasm with` --hom-cov`, the number of hom-cov is half of **homozygous read coverage threshold**.

```sh
#!/bin/bash

#DSUB -n HiFi
#DSUB -R 'cpu=100'
#DSUB --label arm
#DSUB -o %J.out
#DSUB -e %J.err

module purge
module load arm/hifiasm/0.25.0

t=$1
input=$2
fq_dir=$3
hic_data=$4
cov=$5

mkdir $input && cd $input 
cd $input
hifiasm -t $t --hom-cov $cov --h1 $hic_data/${input}_HiC.R1.fq.gz --h2 $hic_data/${input}_HiC.R2.fq.gz  $fq_dir/$input.fq.gz -o ${input} > ${input}.log 2>&1 

ls *p_ctg.gfa | sed 's/.p_ctg.gfa//' | while read id; do awk '/^S/{print ">"$2;print $3}'  $id.p_ctg.gfa > $id.Contig.fa;done
rm -fr *bin


```

## 2 Purge the false positive duplication sequences and microsatellite DNA sequences. 

The Purge_dups was used to puge the false positive duplication sequences with default pipeline ([dfguan/purge_dups: haplotypic duplication identification tool](https://github.com/dfguan/purge_dups)). Furthermore, we calculated the total kmer and unique kmer for each contig with perl script. For those contigs that total_kmer / unique_kmer < 10, we retained it for further analysis, for those contigs that total_kmer/ unique_kmer > 10, we checked whether any genes were predicted by helixer ([weberlab-hhu/Helixer: Using Deep Learning to predict gene annotations](https://github.com/weberlab-hhu/helixer)), and a contig was retained when it was predicted genes.



```shell
#!/bin/bash
#DSUB -n Purge_Dups
#DSUB -R 'cpu=40'
#DSUB --label x86 
#DSUB -o %J.out
#DSUB -e %J.err


module purge

module load x86/minimap2/2.28
module load x86/samtools/1.21  
module load x86/singularity/4.1.5 

ref_dir=$1
fq_dir=$2
prefix=$3

mkdir $prefix && cd $prefix

bin=/share/home/qymeng24/Biosoft/X86/purge_dups/bin

# Purge_dups
minimap2 -x map-hifi -t 40 $ref_dir/$prefix/$prefix.hic.Contig.fa $fq_dir/$prefix.fq.gz  | gzip -c - > $prefix.paf.gz
$bin/pbcstat $prefix.paf.gz 
$bin/calcuts PB.stat > $prefix.cutoffs 2> $prefix.calcults.log

# Step 1
$bin/split_fa $ref_dir/$prefix/$prefix.hic.Contig.fa  > $prefix.asm.split
minimap2 -t 40 -xasm5  $prefix.asm.split $prefix.asm.split | gzip -c - > $prefix.asm.split.self.paf.gz

# Step 2

$bin/purge_dups -2 -T $prefix.cutoffs -c PB.base.cov $prefix.asm.split.self.paf.gz > $prefix.dups.bed 2> $prefix.purge_dups.log

# Step 3

$bin/get_seqs -e $prefix.dups.bed $ref_dir/$prefix/$prefix.hic.Contig.fa 






# Kmer
perl ~/Script/count_kmers.pl -i purged.fa -k 31 > kmer.txt
cat kmer.txt | grep -v Se| awk '$2/$3 < 10' | cut -f 1 | while read id;do samtools faidx purged.fa $id; done > New_Purged.fa
cat kmer.txt | grep -v "Se" | awk '{print $0"\t"$2/$3}' | awk '$4 > 10'  | cut -f 1 | while read id;  do samtools faidx purged.fa $id > $id.Contig.fa ; done 

ls *.Contig.fa | sed 's/.Contig.fa//' | xargs -I {} echo "singularity run /share/home/qymeng24/Biosoft/X86/helixer-docker_helixer_v0.3.3_cuda_11.8.0-cudnn8.sif Helixer.py --fasta-path {}.Contig.fa  --model-filepath /share/home/qymeng24/Biosoft/X86/land_plant_v0.3_a_0100.h5 --subsequence-length 64152 --gff-output-path {}.Contig.gff3" | xargs -I {} echo "dsub -n Hi -R 'cpu=8' -o %J.out -e %J.err \"{}\"" | bash

## check the helixer predict result

rm -fr *Contig.fa

rm -fr $prefix.paf.gz
rm -fr $prefix.asm.split*




cat ~/Script/count_kmers.pl
#!/usr/bin/perl
use strict;
use warnings;
use Getopt::Long;

# 初始化变量
my $input_file;
my $kmer_size = 21;
my $help;

# 处理命令行参数
GetOptions(
    'input|i=s'     => \$input_file,
    'kmer-size|k=i' => \$kmer_size,
    'help|h'        => \$help
) or die "Error in command line arguments\n";

# 显示帮助信息
if ($help || !$input_file) {
    print "Usage: $0 -i input.fasta -k 21\n";
    print "Options:\n";
    print "  -i, --input     Input FASTA file\n";
    print "  -k, --kmer-size K-mer size (default: 21)\n";
    print "  -h, --help      Show this help message\n";
    exit;
}

# 检查k-mer大小是否有效
if ($kmer_size <= 0) {
    die "Error: k-mer size must be a positive integer\n";
}

# 打开输入文件
open(my $fh, '<', $input_file) or die "Cannot open file '$input_file': $!\n";

# 初始化变量
my $current_id = '';
my $current_seq = '';
my $line_count = 0;

# 打印表头
print "Sequence_ID\tTotal_kmers\tUnique_kmers\n";

# 逐行处理FASTA文件
while (my $line = <$fh>) {
    chomp $line;
    $line_count++;
    
    # 处理注释行
    if ($line =~ /^>/) {
        # 处理上一条序列（如果有）
        if ($current_id) {
            process_sequence($current_id, $current_seq, $kmer_size);
        }
        
        # 提取新序列ID
        $current_id = $line;
        $current_id =~ s/^>//;  # 移除开头的>符号
        $current_id =~ s/\s+.*//;  # 保留第一个空格前的部分作为ID
        
        # 重置序列
        $current_seq = '';
    }
    # 处理序列行
    else {
        # 过滤无效字符，只保留ATGC
        $line =~ tr/atgcATGC/ATGCATGC/;
        $current_seq .= $line;
    }
}

# 处理最后一条序列
if ($current_id) {
    process_sequence($current_id, $current_seq, $kmer_size);
}

close($fh);

# 处理序列并统计k-mer
sub process_sequence {
    my ($id, $seq, $k) = @_;
    my $seq_length = length($seq);
    
    # 序列太短，无法生成k-mer
    if ($seq_length < $k) {
        print "$id\t0\t0\n";
        return;
    }
    
    # 初始化k-mer计数器
    my %kmer_counts;
    my $total_kmers = 0;
    
    # 生成并统计k-mer
    for (my $i = 0; $i <= $seq_length - $k; $i++) {
        my $kmer = substr($seq, $i, $k);
        $kmer_counts{$kmer}++;
        $total_kmers++;
    }
    
    # 计算唯一k-mer数目
    my $unique_kmers = scalar keys %kmer_counts;
    
    # 输出结果
    print "$id\t$total_kmers\t$unique_kmers\n";
}
```

## 3 Remove Pltd sequences from assembly.

The Mitochondria (OL789880-OL789881) and chloroplast (OL789882) sequences were downloaded from GenBank([Frontiers | Genetic diversity of Coffea arabica L. mitochondrial genomes caused by repeat- mediated recombination and RNA editing](https://www.frontiersin.org/journals/plant-science/articles/10.3389/fpls.2023.1261012/full)).

To remove the pltd sequences from our assembly, the contig sequences shorter than 1Mb was extracted and aligned to the pltd genomes with nucmer (MUMmer v4.0.0), and was removed if the alignment length to the pltd genomes more than 20%.

```shell
#!/bin/bash
#DSUB -n Remove_Mt_Pt
#DSUB -R 'cpu=10'
#DSUB --label x86 
#DSUB -o %J.out
#DSUB -e %J.err


module purge
module load x86/samtools/1.21


ref_dir=$1
bin=$2
out_dir=$3
prefix=$4

mkdir $prefix && cd $prefix


mkdir Hap1 && cd Hap1

samtools faidx $ref_dir/$prefix/Hap1/New_Purged.fa 
cat  $ref_dir/$prefix/Hap1/New_Purged.fa.fai  | awk '$2 < 1000000' | cut -f 1 | while read id; do samtools faidx $ref_dir/$prefix/Hap1/New_Purged.fa $id ; done > $prefix.short.fa
$bin/nucmer -t 10 /share/home/qymeng24/Coffee/HiFi/HiFiasm/04_Pltd/Carabica_Mt_Pt.fasta $prefix.short.fa -p $prefix
$bin/show-coords -crl -TH $prefix.delta > $prefix.coords
perl ~/Script/Statistics_Alignment_Information.pl $prefix.coords > $prefix.stats

cat $prefix.stats | awk '$6/$5 > 0.2 {print $2}' | sort | uniq  > Pt_Mt 

cat  $ref_dir/$prefix/Hap1/New_Purged.fa.fai  | grep -v -f Pt_Mt -w | cut -f 1 | while read id; do samtools faidx $ref_dir/$prefix/Hap1/New_Purged.fa $id ; done > $out_dir/$prefix.Hap1.Contig.fa



cat ~/Script/Statistics_Alignment_Information.pl 
#!/usr/bin/env perl

use warnings;
use strict;

my %chr_len;
my %strand;
my %align_length;
my %ref_align;
my %ref_len;

open F,"$ARGV[0]" or die "can not open the file!\n";
while(<F>){
	chomp;
	my @arr = split /\t/;
#819056	850323	50200275	50231538	31268	31264	99.97	54177763	50838376	0.06	0.06	Chr10c	Chr10e
#830313	988234	50211535	50369475	157922	157941	99.98	54177763	50838376	0.29	0.31	Chr10c	Chr10e
	$chr_len{$arr[12]} = $arr[8];
	$ref_len{$arr[11]} = $arr[7];
	if ( $arr[3] - $arr[2] > 0){
		for (my $i = $arr[2]; $i < $arr[3]; $i ++){
			$align_length{$arr[11]}{$arr[12]}{'positive'}{$i} = 1;
		}
	}else{
		for (my $i = $arr[3]; $i < $arr[2]; $i ++){
			$align_length{$arr[11]}{$arr[12]}{'negative'}{$i} = 1;

		}
	}
	if ( $arr[1] - $arr[0] > 0){
		for (my $i = $arr[0]; $i < $arr[1]; $i ++){
			$ref_align{$arr[11]}{$arr[12]}{$i} = 1;
		}
	}
}

foreach my $ref_chr (keys %align_length){
	foreach my $que_chr (keys %{$align_length{$ref_chr}}){
		foreach my $strand (keys %{$align_length{$ref_chr}{$que_chr}}){
			my $length = keys %{$align_length{$ref_chr}{$que_chr}{$strand}};
			my $ref_length = keys %{$ref_align{$ref_chr}{$que_chr}};
			print "$ref_chr\t$que_chr\t$strand\t$length\t$chr_len{$que_chr}\t$ref_length\t$ref_len{$ref_chr}\n";
		}
	}
}

close F;


```

## 4 The haplotype assemblies were scaffolded With Haphic

The haplotype-phased genome assemblies were scaffolded into chromosome-scale pseudomolecules with haphic through three round analysis . In the first and second rounds, two haplotypes were scaffolded with haphic and manual corrected by the Juicebox, respesitively. In third round, the noval scaffod.fa and AGP file was combined with two haplotype scaffold and AGP files, then edited the  juiceboax.sh and perfomed the haphic.

```shell
#!/bin/bash

#DSUB -n ALLHiC
#DSUB -R 'cpu=50'
#DSUB --label x86
#DSUB -o %J.out
#DSUB -e %J.err


module purge
module load x86/samtools/1.21 


input=$1

hic_dir=$2
ref_dir=$3

bwa=bwa
samblaster=samblaster 
HapHiC=HapHiC

mkdir $input && cd $input


mkdir Hap1 && cd Hap1
# (1) Align Hi-C data to the assembly, remove PCR duplicates and filter out secondary and supplementary alignments
$bwa index $ref_dir/$input.Hap1.Contig.fa
$bwa mem -5SP -t 50 $ref_dir/$input.Hap1.Contig.fa $hic_dir/${input}_HiC.R1.fq.gz $hic_dir/${input}_HiC.R2.fq.gz | $samblaster | samtools view - -@ 50 -S -h -b -F 3340 -o $input.HiC.bam

# (2) Filter the alignments with MAPQ 1 (mapping quality ≥ 1) and NM 3 (edit distance < 3)
$HapHiC/utils/filter_bam $input.HiC.bam 1 --nm 3 --threads 50 | samtools view - -b -@ 50 -o $input.HiC.filtered.bam

$HapHiC/haphic pipeline $ref_dir/$input.Hap1.Contig.fa $input.HiC.filtered.bam 22 --threads 50 --processes 50 --correct_nrounds 2

cd 04.build && bash juicebox.sh


cd ..
mkdir Hap2 && cd Hap2
# (1) Align Hi-C data to the assembly, remove PCR duplicates and filter out secondary and supplementary alignments
$bwa index $ref_dir/$input.Hap2.Contig.fa
$bwa mem -5SP -t 50 $ref_dir/$input.Hap2.Contig.fa $hic_dir/${input}_HiC.R1.fq.gz $hic_dir/${input}_HiC.R2.fq.gz | $samblaster | samtools view - -@ 50 -S -h -b -F 3340 -o $input.HiC.bam

# (2) Filter the alignments with MAPQ 1 (mapping quality ≥ 1) and NM 3 (edit distance < 3)
$HapHiC/utils/filter_bam $input.HiC.bam 1 --nm 3 --threads 50 | samtools view - -b -@ 50 -o $input.HiC.filtered.bam

$HapHiC/haphic pipeline $ref_dir/$input.Hap2.Contig.fa $input.HiC.filtered.bam 22 --threads 50 --processes 50 --correct_nrounds 2

cd 04.build && bash juicebox.sh


cd ..
mkdir TwoHap && cd TwoHap
# (1) Align Hi-C data to the assembly, remove PCR duplicates and filter out secondary and supplementary alignments
cat $ref_dir/$input.Hap1.Contig.fa $ref_dir/$input.Hap2.Contig.fa > $input.Twohap.fa
$bwa index $input.Twohap.fa
$bwa mem -5SP -t 50 $input.Twohap.fa $hic_dir/${input}_HiC.R1.fq.gz $hic_dir/${input}_HiC.R2.fq.gz | $samblaster | samtools view - -@ 50 -S -h -b -F 3340 -o $input.HiC.bam

# (2) Filter the alignments with MAPQ 0 (mapping quality ≥ 0) and NM 3 (edit distance < 3)
$HapHiC/utils/filter_bam $input.HiC.bam 0 --nm 3 --threads 50 | samtools view - -b -@ 50 -o $input.HiC.filtered.bam



vim juicebox.sh
bash juicebox.sh

```
