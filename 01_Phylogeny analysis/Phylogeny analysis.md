# Phylogeny analysis of Coffee arabica



## 4DTV

```sh
# 提取SNP

gatk SelectVariants -R $REF -V $input --select-type-to-include SNP -O $SNP
gatk VariantFiltration -R  $REF -V $SNP --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0 || SOR > 3.0"  --filter-name "Filter"  -O SNP.vcf.gz


zcat SNP.vcf.gz | awk '$7!~/Filter/' | vcftools --vcf - --maf 0.05 --max-missing 0.2 --recode --recode-INFO-all --stdout > SNP.vcf


perl ~/Script/Change_SNPID.pl  SNP.vcf > NewName_SNP.vcf 

# 计算4D sites

iTools Gfftools  getCdsPep   -Ref $ref -Gff $gff -OutPut $output -4DSite

zcat $output | awk '{print $1"_"$2}' > 4DTV.snp

vcftools --vcf SNP.vcf --snps 4DTV.snp --recode --recode-INFO-all --stdout  > 4DTV.vcf


```

## Phylogeny tree 

```sh
## Phylogeny tree


VCF2Dis	-InPut	4DTV	-OutPut p_dis.mat
fastme -i p_dis.mat  -B -b 1000 -T 10  -o 4DTV -n NJ


# itol



## PCA

vcftools --vcf 4DTV.vcf --plink --out plink 
plink --file plink --allow-extra-chr --make-grm-bin --out plink 
gcta64 --grm plink --pca 20 --out pcaroot


## Admixture



plink --allow-extra-chr --vcf 4DTV.vcf  -recode12 --out plink_out
plink --allow-extra-chr --noweb --file plink_out   --hwe 0.0001 --make-bed --out 4DTV




for K in `seq 1 10`
do 

admixture  --cv 4DTV.bed $K -j20 | tee log${K}.out

done

```



