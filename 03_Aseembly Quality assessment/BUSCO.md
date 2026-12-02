# BUSCO

```sh
$index=$1

singularity exec busco_v5.1.3_cv1.sif busco -i $index.fa -o $index -m geno -l  eudicots_odb10 --offline    -c 20
```

