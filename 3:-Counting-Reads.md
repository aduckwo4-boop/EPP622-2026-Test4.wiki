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
    -F GFF \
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
### Results
Path: /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/3_featureCounts/
Example file: /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/3_featureCounts/Col_0h_rep1..counts.txt

| Sample | Assigned | Unassigned MultiMapping | Unassigned NoFeatures | Unassigned Ambiguity |
|---|---|---|---|---|
| Col_0h_rep1 | 50,121,985 | 1,423,029 | 296,437 | 143,334 |
| Col_0h_rep2 | 50,917,433 | 1,428,510 | 293,529 | 148,351 |
| Col_0h_rep3 | 47,976,867 | 1,371,563 | 264,180 | 134,022 |
| Col_3h_rep1 | 51,823,262 | 1,431,592 | 382,630 | 144,229 |
| Col_3h_rep2 | 54,961,394 | 1,433,007 | 407,537 | 149,958 |
| Col_3h_rep3 | 48,247,435 | 1,418,732 | 362,385 | 132,741 |

The featureCounts results showed that most reads were successfully assigned to annotated genes across all six samples. Assigned counts ranged from approximately 47 to 54 million, with most of the reads assigned. The largest unassigned category was MultiMapping, indicating reads that aligned to multiple genomic locations. Smaller numbers of reads were unassigned because they did not overlap annotated features (NoFeatures) or overlapped features ambiguously (Ambiguity). Assignment statistics were similar between the 0h control and 3h cold-stressed samples, suggesting consistent counting performance across treatments.