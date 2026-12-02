```bash
cd /lustre/isaac24/proj/UTK0505/YOURUSERID/rnaseq/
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
multiqc .
```

```bash
scp aduckwo4@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/2_star/multiqc_report.html ~/Downloads

#scp: copies the MultiQC report from ISAAC to the local computer
#~/Downloads: saves the report in the Downloads folder
```