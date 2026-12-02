# Merqury

```shell
#!/bin/bash
#DSUB -n Merqury
#DSUB -R 'cpu=10'
#DSUB -q  x86#DSUB -aa
#DSUB -o %J.out
#DSUB -e %J.err

export PATH=$PATH:/share/home/qymeng24/Biosoft/X86/meryl-1.4.1/binexport MERQURY=/share/home/qymeng24/Biosoft/X86/merqury
fa_dir=/share/home/qymeng24/Coffee/Genome/DeNove/00_Ref
fq_dir=/share/home/qymeng24/Coffee/HiFi/HiFiReads
for i in /share/home/qymeng24/Coffee/HiFi/HiFiReads/*fq.gz;
do
index=$(basename $i | sed 's/.fq.gz//')
meryl count k=25 $i  threads=10 memory=50g output $index.meryl

ln -s $fa_dir/$index.Hap1.Chr.fa asm_${index}.Hap1.fasta
ln -s $fa_dir/$index.Hap2.Chr.fa asm_${index}.Hap2.fasta

$MERQURY/merqury.sh $index.meryl asm_${index}.Hap1.fasta $index.Hap1   
$MERQURY/merqury.sh $index.meryl asm_${index}.Hap2.fasta $index.Hap1
rm -fr $index.meryl
done
```

