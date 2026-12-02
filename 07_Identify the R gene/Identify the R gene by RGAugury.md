# Identify the R gene by RGAugury

## RGAugury

```sh
singularity run -B $PWD:/database rgauguryv2.2.sif bash -c "
export PATH=/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin:/opt/hmmer3.3.2/bin:/opt/phobius:/opt/ncbi-blast-2.2.31+/bin:/opt/rgaugury:/opt/rgaugury/coils:/opt/interproscan:/opt/pfamscan:/opt/cvit.1.3
export PFAMDB=/database/pfamdb
export COILSDIR=/opt/rgaugury/coils
export PERL5LIB=/opt/pfamscan:\$PERL5LIB
export JAVA_HOME=/usr/lib/jvm/java-15-openjdk-amd64
/opt/rgaugury/RGAugury.pl -p test.fa -d pfam -c 50 -e 1e-5
"
```

