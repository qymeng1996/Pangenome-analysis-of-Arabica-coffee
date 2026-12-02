# Gene Annotation

## Transcriptome

```sh

hisat2-build -p 10 $input $input

for i in ../RNA/*.1.fq.gz;

do

index=$(basename $i | sed 's/.1.fq.gz//')

hisat2 -x ../../00_Ref/$input -1 ../RNA/$index.1.fq.gz -2 ../RNA/$index.2.fq.gz -p 20 | samtools view -bhS -q 30 > $input.$index.bam
samtools sort -@ 20 $input.$index.bam -o $input.$index.sorted.bam
rm -fr $input.$index.bam
done

samtools merge -@ 20 $input.*sorted.bam -o $input.bam


singularity exec ~/Biosoft/X86/Trinity_2.12.0.sif Trinity --genome_guided_bam  QJ_h1.genome.fa.bam --max_memory 500G --genome_guided_max_intron 10000 --CPU 30 --output trinity_${index}


mv trinity_${index}/Trinity-GC.fasta trinity_${index}.fasta

/share/software/app/arm/pasa/2.5.3/bin/seqclean trinity_${index} -v /share/home/qymeng24/Biosoft/X86/UniVec


 
 
/share/software/app/arm/pasa/2.5.3/Launch_PASA_pipeline.pl -c alignAssembly.config --CPU 30 -C -R -g ../../00_Ref/$index -t trinity_${index}.fasta.clean -T -u  trinity_${index}.fasta --ALIGNERS blat
 
 
 
pasa_asmbls_to_training_set.dbi --pasa_transcripts_fasta $index.assemblies.fasta --pasa_transcripts_gff3 $index.pasa_assemblies.gff3 > training.log
 
```

## ab initio gene prediction

```
## Helixer

input=$1
output=$2

module load x86/singularity/4.1.5    


singularity run /share/home/qymeng24/Biosoft/X86/helixer-docker_helixer_v0.3.3_cuda_11.8.0-cudnn8.sif Helixer.py --fasta-path $input  --model-filepath /share/home/qymeng24/Biosoft



## ANNOVE


python /share/home/qymeng24/Biosoft/ARM/ANNEVO/annotation.py --genome $input --model_path /share/home/qymeng24/Biosoft/ARM/ANNEVO/ANNEVO_model/ANNEVO_Embryophyta.pt --output $output.gff3 --threads 20 



## Augusuts

module load arm/augustus/3.5.0     

input=$1
output=$2


augustus --species=arabidopsis --strand=both --genemodel=complete --gff3=on  $input > $output.out

/share/software/app/arm/evidencemodeler/2.1.0/EvmUtils/misc/augustus_GFF3_to_EVM_GFF3.pl   $output.out
 > $output.gff3



```

## Homologous evidence

```
java -jar /share/home/qymeng24/Biosoft/X86/GeMoMa/GeMoMa-1.8.jar  CLI GeMoMaPipeline threads=20 AnnotationFinalizer.r=SIMPLE AnnotationFinalizer.p=Coffee o=true a=Ref/coffea_canephora.gene.gff3.gz g=Ref/coffea_canephora.fa.gz tblastn=true  b=/share/software/app/x86/blast/2.16.0/bin  threads=30  t=../00_Ref/$index.fa outdir=$index


/share/software/app/arm/evidencemodeler/2.1.0/EvmUtils/misc/GeMoMa_gff_to_gff3.pl final_annotation.gff > ../$index.gff3 
```

## EvidenceModel

```sh
cat ../04_PASA/Bam/G1_h1/$index.assemblies.fasta.transdecoder.genome.gff3  > ${index}_transcript_alignments.gff3 
cat ../05_Homo/$index.gff3 >${index}_protein_alignments.gff3



cat ../01_Helixer/$index.gff3 > ${index}_gene_predictions.gff3
cat ../02_ANNOVE/$index.gff3 >> ${index}_gene_predictions.gff3
cat ../03_Augusuts/$index.gff3 >> ${index}_gene_predictions.gff3


EVidenceModeler --sample_id $index --genome ../00_Ref/$index.genome.fa --weights weights.txt --gene_predictions ${index}_gene_predictions.gff3  --protein_alignments ${index}_protein_alignments.gff3 --transcript_alignments ${index}_gene_predictions.gff3 --segmentSize 100000 --overlapSize 20000 --CPU  100 


```

## ATAG

```
# 过滤不完成的
/share/home/qymeng24/Biosoft/X86/AGAT/bin/agat_sp_filter_incomplete_gene_coding_models.pl -gff $index.EVM.gff3 -fa ../00_Ref/$index.genome.fa -o $index.complement.gff3

# 过滤短于50aa的
/share/home/qymeng24/Biosoft/X86/AGAT/bin/agat_sp_filter_by_ORF_size.pl --gff $index.complement.gff3 --size 49 -o  $index.complement_gt50.gff3 

# 以EVM为骨架，填补ANNOVE的结果
/share/home/qymeng24/Biosoft/X86/AGAT/bin/agat_sp_complement_annotations.pl -r $index.complement_gt503_sup49.gff -a ../02_ANNOVE/$index.gff3 -o $index.ann.gff3 


```

## Gene annotation

```
？ Interproscan
eggnog

易科
```

