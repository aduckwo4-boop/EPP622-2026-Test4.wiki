### STAR
```bash
cd /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/
mkdir 2_star
cd 2_star
nano starindex.qsh

#cd: changes to specified directory
#mkdir: creates a new directory
#nano: opens a text editor to create the STAR indexing script
```

```bash
#!/bin/bash
#SBATCH --job-name star_index
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=aduckwo4@utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

mkdir -p Star_index

STAR \
--runMode genomeGenerate \
--genomeDir ./Star_index \
--genomeFastaFiles /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/GCA_000001735.2_TAIR10.1_genomic.fna \
--runThreadN 8 \
--genomeSAindexNbases 12 \
--sjdbGTFfile /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/reference/genomic_modified.gff \
--sjdbGTFtagExonParentTranscript Parent \
--sjdbGTFtagExonParentGene gene \
--sjdbGTFtagExonParentGeneName locus_tag \
--sjdbOverhang 149

#SB​​ATCH: specifies job resources and settings for SLURM
#eval: initializes conda in the batch script
#conda activate: activates the rnaseq environment
#mkdir -p: creates the STAR index directory if it does not exist
#STAR: runs the STAR RNA-seq aligner
#--runMode genomeGenerate: generates a reference genome index
#--genomeDir: specifies where the genome index is saved
#--genomeFastaFiles: specifies the reference genome FASTA file
#--runThreadN: uses 8 threads
#--genomeSAindexNbases: sets the length of the suffix array index strings
#--sjdbGTFfile: specifies the gene annotation file
#--sjdbGTFtagExonParentTranscript: identifies the transcript associated with each exon
#--sjdbGTFtagExonParentGene: identifies the gene associated with each exon
#--sjdbGTFtagExonParentGeneName: identifies the gene name attribute
#--sjdbOverhang: sets the splice junction overhang length
```

```bash
sbatch starindex.qsh
nano mapping.qsh

#sbatch: submits the STAR indexing script to SLURM
#nano: opens a text editor to create the STAR mapping script
```

```bash
#!/bin/bash
#SBATCH --job-name star
#SBATCH --nodes=1
#SBATCH --cpus-per-task=8
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=aduckwo4@utk.edu
#SBATCH --mem=64G

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# Run star on each of the sequence sets
for R1 in /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*1.fastq.gz
do
    # Get R2 name by switching the _1 with _2, retaining the full path
    R2="${R1/_1.fastq/_2.fastq}"

    # Build a short sample name.
    # Step 1: ${VAR##*/} removes everything up to and including the last "/", i.e. remove path
    # Step 2: ${VAR%pattern} removes "pattern" from the END, leaving just the sample name
    SAMPLE="${R1##*/}"
    SAMPLE="${SAMPLE%_1.fastq.gz}"

    echo "$R1 $R2 $SAMPLE"

    STAR \
     --genomeDir ./Star_index \
     --readFilesIn $R1 $R2 \
     --readFilesCommand zcat \
     --outFileNamePrefix ${SAMPLE}. \
     --outSAMtype BAM SortedByCoordinate \
     --runThreadN 8 \
     --outTmpDir ./tmp_${SAMPLE}

done

#SB​​ATCH: specifies job resources and settings for SLURM
#--mem=64G: requests 64 GB of memory
#eval: initializes conda in the batch script
#conda activate: activates the rnaseq environment
#for R1: loops through all forward-read FASTQ files
#do: begins the loop
#R2: identifies the matching reverse-read FASTQ file
#SAMPLE: removes the directory path and file extension to get the sample name
#echo: prints the read file paths and sample name
#STAR: aligns RNA-seq reads to the reference genome
#--genomeDir: specifies the reference genome index
#--readFilesIn: specifies the paired-end FASTQ files
#--readFilesCommand zcat: decompresses FASTQ files during alignment
#--outFileNamePrefix: sets the prefix for output files
#--outSAMtype BAM SortedByCoordinate: outputs coordinate-sorted BAM files
#--runThreadN: uses 8 threads
#--outTmpDir: specifies a temporary directory for each sample
#done: ends the loop
#multiqc .: combines STAR alignment reports in the current directory
```

```bash
sbatch mapping.qsh

#sbatch: submits the script to SLURM
```

```bash
multiqc .
```

```bash
scp aduckwo4@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/2_star/multiqc_report.html ~/Downloads

#scp: copies the MultiQC report from ISAAC to the local computer
#~/Downloads: saves the report in the Downloads folder
```

### Results
STAR BAM output directory:/lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/2_star/
Example BAM output: /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/2_star/Col_0h_rep1.Aligned.sortedByCoord.out.bam
STAR MultiQC Path:/lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/2_star/multiqc_report.html


| Sample Name | Total reads | Aligned | Uniq aligned | Avg. mapped len | Annotated splices | Mismatch rate | Del rate | Del len | Ins rate | Ins len |
|---|---|---|---|---|---|---|---|---|---|---|
| Col_0h_rep1 | 26.0M | 98.5% | 97.4% | 287.2bp | 25.2M | 0.2% | 0.0% | 1.5bp | 0.0% | 1.3bp |
| Col_0h_rep2 | 26.4M | 98.4% | 97.3% | 287.7bp | 25.5M | 0.1% | 0.0% | 1.5bp | 0.0% | 1.3bp |
| Col_0h_rep3 | 24.9M | 98.4% | 97.3% | 287.8bp | 24.0M | 0.2% | 0.0% | 1.5bp | 0.0% | 1.2bp |
| Col_3h_rep1 | 26.9M | 98.4% | 97.3% | 287.1bp | 24.7M | 0.2% | 0.0% | 1.5bp | 0.0% | 1.2bp |
| Col_3h_rep2 | 28.5M | 98.5% | 97.5% | 288.5bp | 26.5M | 0.2% | 0.0% | 1.5bp | 0.0% | 1.3bp |
| Col_3h_rep3 | 25.1M | 98.4% | 97.3% | 287.5bp | 23.0M | 0.2% | 0.0% | 1.5bp | 0.0% | 1.3bp |

The STAR alignment results showed consistently high mapping rates across all six samples. Approximately 98.4–98.5% of reads aligned to the Arabidopsis reference genome, with 97.3–97.5% aligning uniquely. The average mapped length ranged from 287.1 to 288.5 bp, and the number of annotated splices ranged from 23.0 to 26.5 million. Mismatch rates were low at 0.1–0.2%, while insertion and deletion rates were approximately 0.0% when rounded to one decimal place. Overall, the alignment statistics were similar between the 0h control and 3h cold-stressed samples, suggesting consistent alignment quality across treatments. These results indicate that the reads aligned well to the reference genome.

