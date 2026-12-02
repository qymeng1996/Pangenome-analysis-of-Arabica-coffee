# TE Annotation

## RunEDTA

```
mkdir 01_EDTA

fa_dir=/share/home/qymeng24/Coffee/Genome/DeNove/00_Ref

for i in //share/home/qymeng24/Coffee/Genome/DeNove/00_Ref/*Chr.fa;
do

index=$(basename $i | sed 's/.Chr.fa//')

dsub -n $index -R 'cpu=30' -o $index.log -q x86 -aa "perl /share/home/qymeng24/Biosoft/X86/EDTA/EDTA.pl --genome $i --step all --sensitive  1 --anno  1 --evaluate 1 --threads 30"


done
```

## RunDeepTE

```
mkdir 02_DeepTE

for i in /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/*TElib.fa;
do

index=$(basename $i | sed 's/.mod.EDTA.TElib.fa//')

# 提取 non-LTR和LTR序列
cat $i | grep LTR | sed 's/>//' | /share/home/qymeng24/Biosoft/X86/seqtk/seqtk subseq $i - > $index.LTR.fa
cat $i | grep -v LTR | sed 's/>//' | /share/home/qymeng24/Biosoft/X86/seqtk/seqtk subseq $i - > $index.non-LTR.fa

#使用DeepTE对LTR进行预测
python /share/home/qymeng24/Biosoft/X86/DeepTE/DeepTE.py -i $index.LTR.fa -sp P -m_dir /share/home/qymeng24/Biosoft/X86/DeepTE/Plants_model -fam LTR 1> $index.LTR.log 2>&1

#修改输出的LTR的名字
cat opt_DeepTE.fasta | sed 's#LTR/unknown__ClassI_LTR_Copia#LTR/Copia#g' | sed 's#LTR/unknown__ClassI_LTR_Gypsy#LTR/Gypsy#g' | sed 's#LTR/unknown__ClassI_LTR#LTR/unknown#g' | sed 's#LTR/Copia__ClassI_LTR_Copia#LTR/Copia#g' | sed 's#LTR/Copia__ClassI_LTR_Gypsy#LTR/Gypsy#g' | sed 's#LTR/Copia__ClassI_LTR#LTR/unknown#g' | sed 's#LTR/Gypsy__ClassI_LTR_Copia#LTR/Copia#g' | sed 's#LTR/Gypsy__ClassI_LTR_Gypsy#LTR/Gypsy#g' | sed 's#LTR/Gypsy__ClassI_LTR#LTR/unknown#g' | sed 's#Caulimovirus__ClassI_LTR_Gypsy#Gypsy#g' | sed 's#Caulimovirus__ClassI_LTR#unknown#g' > $index.LTR_DeepTE.fa

mv /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.final/$index.mod.EDTA.TElib.fa /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.final/$index.mod.EDTA.TElib.fa.bac
mv /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.TElib.fa /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.TElib.fa.bac

cat $index.LTR_DeepTE.fa $index.non-LTR.fa > /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.TElib.fa
cat $index.LTR_DeepTE.fa $index.non-LTR.fa > /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.final/$index.mod.EDTA.TElib.fa

done
```

## RunTEsorter

```sh
mkdir 03_TEsorter


cat /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.anno/$index.mod.EDTA.TEanno.out | awk '\$10 !~ /TE_/' | awk '{print \$5,\$6,\$7}'|sed 's/\s/\t/g' > $index.singleton.bed

bedtools getfasta -fi $ref_dir/$index.fa -bed $index.singleton.bed -fo $index.singleton.fa

TEsorter -db rexdb-plant -p 30 $index.singleton.fa




perl new_filter_and_correct_TEsorter_result.pl /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.anno/$index.mod.EDTA.TElib.fa.rexdb-plant.cls.tsv $index.singleton.fa.rexdb-plant.cls.tsv /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.anno/$index.EDTA.TEanno.out $index.fa.mod.EDTA.TElib.fa.rexdb-plant.cls.tsv_corrected2 $index.mod.EDTA.TEanno.out_corrected2

perl EDTA/bin/buildSummary.pl -maxDiv 40 -stats /share/home/qymeng24/Coffee/Genome/DeNove/04_EDTA/01_EDTA/$index.mod.EDTA.anno/$index.mod.stats $index.mod.EDTA.TEanno.out_corrected2 > $$index.TE.sum2 2>/dev/null

```





## RunLAI

```sh
cd 01_EDTA

mkdir LAI

for index in xx;
do


perl ~/Biosoft/X86/EDTA/bin/gff2bed.pl ../$index.Chr.fa.mod.EDTA.TEanno.gff3 structural > $index.mod.EDTA.TEanno.struc.bed

grep LTR $index.mod.EDTA.TEanno.struc.bed|grep struc|awk '{print $1":"$2".."$3"\t"$7}' > $index.mod.EDTA.TEanno.LTR.pass.list

perl -nle 'my ($chr, $s, $e, $anno, $dir, $supfam)=(split)[0,1,2,3,8,12]; print "10000 0.001 0.001 0.001 $chr $s $e NA $dir $anno $supfam"' $index.mod.EDTA.TEanno.struc.bed > $index.out.EDTA.TEanno.out

/share/home/qymeng24//Biosoft/X86/LTR_retriever/LAI -genome ../$index.Chr.fa -intact $index.mod.EDTA.TEanno.LTR.pass.list -all $index.out.EDTA.TEanno.out -lq -t 50 

done

```



# Scripts

```perl
#cat new_filter_and_correct_TEsorter_result.pl 
#/usr/bin/perl

die"usage:perl $0 <TE_fam_tesorter_tsv> <single_tesorter_tsv> <fa.mod.EDTA.TEanno.out> <corrected_teanno corrected.fa.mod.EDTA.TEanno.out> > outfile" unless @ARGV ==5;

my %hash;
open my $tsv,"$ARGV[0]" or die;
open my $out1,">$ARGV[3]" or die;
while(<$tsv>){
chomp;
my @line=split/\t/;
if($line[0]=~/^#/){print $out1 join("\t",$line[0],"TE_correct_name",@line[1,2,3,4,5,6]),"\n";next};
if($line[3] eq "unknown"){next};
my @name=split/\#/,$line[0];
$hash{$name[0]}=$line[1]."/".$line[2];
my $new_name=$name[0]."#".$line[1]."/".$line[2];
print $out1 join("\t",$line[0],$new_name,@line[1,2,3,4,5,6]),"\n";
}
close $tsv;

open my $single,"$ARGV[1]" or die;
while(<$single>){
chomp;
my @line=split/\t/;
if($line[0]=~/^#/){next};
if($line[3] eq "unknown"){next};
$hash{$line[0]}=$line[1]."/".$line[2];
my $new_name=$line[0]."#".$line[1]."/".$line[2];
print $out1 join("\t",$line[0],$new_name,@line[1,2,3,4,5,6]),"\n";
}
close $single;close $out1;

open my $TEanno_out,"$ARGV[2]" or die;
open my $out2,">$ARGV[4]" or die;
while(<$TEanno_out>){
chomp;
my @line=split/\s/;
my $id=$line[10];
if(exists $hash{$line[9]}){$id=$hash{$line[9]};};
print $line[9],"\t",$hash{$line[9]},"\n";
print $out2 join("\t",@line[0,1,2,3,4,5,6,7,8,9],$id),"\n";

}
close $TEanno_out;close $out2;
```

