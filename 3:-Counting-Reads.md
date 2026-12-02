### Counting Reads
```bash
conda activate rnaseq
conda install subread

#conda activate: activates the rnaseq environment
#conda install: installs the subread package containing featureCounts
```
```bash
cd /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq
mkdir 3_featureCounts
cd 3_featureCounts
nano featureCounts.qsh

#cd: changes to specified directory
#mkdir: creates a new directory
#nano: opens a text editor to create the featureCounts script
```

```bash
#!/bin/bash
#SBATCH --job-name ftrCnts
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=aduckwo4@utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Run star on each of the sequence sets
for BAM in /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/2_star/*bam
do

    # Build a short sample name. ../02_star/Col_0h_rep1Aligned.sortedByCoord.out.bam
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${BAM##*/}"
    SAMPLE="${SAMPLE%Aligned.sortedByCoord.out.bam}"

    echo "$BAM $SAMPLE"

    featureCounts \
    -p \
    -s 2 \
    -T 8 \
    -t gene \
    -g ID \
    -F GTF \
    -a /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
    -o ${SAMPLE}.counts.txt \
    $BAM
done

#SBATCH: specifies job resources and settings for SLURM
#eval: initializes conda in the batch script
#conda activate: activates the rnaseq environment
#for BAM: loops through all BAM files from STAR alignment
#do: begins the loop
#SAMPLE: removes the directory path and BAM file suffix to get the sample name
#echo: prints the BAM file path and sample name
#featureCounts: counts reads assigned to annotated genomic features
#-p: specifies paired-end sequencing data
#-s 2: specifies reversely stranded sequencing data
#-T 8: uses 8 threads
#-t gene: counts features annotated as genes
#-g ID: groups features using the ID attribute
#-F GTF: specifies the annotation file format
#-a: specifies the gene annotation file
#-o: specifies the output count file
#$BAM: specifies the input BAM file
#done: ends the loop
```

```bash
sbatch featureCounts.qsh
multiqc .

#sbatch: submits the featureCounts script to SLURM
#multiqc .: combines featureCounts summary reports in the current directory
```