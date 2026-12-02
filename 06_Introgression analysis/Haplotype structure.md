# Haplotype Strucute

## Mashtree

```sh
# 提取染色体序列

samtools faidx ET39.Chr.fa


for i in ./*Chr.fa;

do 
index=$(basename $i | sed 's/.Chr.fa//')

cat ET39.Chr.fa.fai | cut -f 1 | while read chr; do samtools faidx $i $chr > $index.$chr.fa;

done


mashtree   --numcpus 16   --kmerlength 31   --sketch-size 10000   --outmatrix $chr.matix *.$chr.fa
```

