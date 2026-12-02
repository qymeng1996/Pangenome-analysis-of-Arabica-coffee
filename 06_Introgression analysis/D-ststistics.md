# D-statistics

## Dsuite分析

```sh
## 提取SubCC的VCF
vcftools --vcf $vcf --chr $chr --recode-INFO-all --recode --stdout > SubCC.vcf


## Dsuite分析

# cat tree
(((TB,(C1,C2)),CC),Outgroup);

Dsuite  Dtrios    -t tree SubCC.vcf.gz Pop  
```

## ABAB-BABA analysis

```sh
for i in chrxx;
do


vcftools --vcf SubCC.vcf --chr $i --recode --recode-INFO-all --stdout > $i.vcf 

python ~/biosoft/genomics_general/VCF_processing/parseVCF.py  -i $i.vcf.gz --skipIndels --minQual 30 --gtf flag=DP min=5 max=50 -o $i.geno.gz 


python ~/biosoft/genomics_general/ABBABABAwindows.py  -g $i.geno.gz -f phased -o $i.CC_HDT.csv -w 100000 -m 100 -s 20000 -P1 TB -P2 C1 -P3 CC -O Outgroup -T 10 --minData 0.5 --popsFile Pop --writeFailedWindows 




done

```
