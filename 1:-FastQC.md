### FastQC

```bash
cd /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq
mkdir 1_fastqc
cd 1_fastqc
conda create -n rnaseq multiqc fastqc star
conda activate rnaseq
nano fastqc.qsh

#cd: changes to specified directory
#mkdir: creates a new directory
#conda create -n: creates a new environment with the specified programs
#conda activate: activates the conda environment
#nano: opens a text editor to create the FastQC script
```

```bash
#!/bin/bash
#SBATCH --job-name fastqc
#SBATCH --nodes=1
#SBATCH --cpus-per-task=4
#SBATCH -A ISAAC-UTK0505
#SBATCH --partition=short
#SBATCH --qos=short
#SBATCH --time=02:00:00
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=aduckwo4@utk.edu

# Activate the conda environment
eval "$(conda shell.bash hook)"
conda activate rnaseq

# make output dir 
mkdir -p fastqc_output

# run fastqc on all files
fastqc --outdir ./fastqc_output -t 4 /lustre/isaac24/proj/UTK0505/module4_rnaseq_data/data/raw/*.fastq.gz

# summarize with multiqc
multiqc ./fastqc_output

#SB​​ATCH: specifies job resources and settings for SLURM
#eval: initializes conda in the batch script
#conda activate: activates the rnaseq environment
#mkdir -p: creates the output directory if it does not exist
#fastqc: checks the quality of raw sequencing reads
#--outdir: specifies where FastQC results are saved
#-t 4: uses 4 threads
#*.fastq.gz: selects all compressed FASTQ files
#multiqc: combines FastQC results into one summary report
```

```bash
sbatch fastqc.qsh

#sbatch: submits the FastQC script to SLURM
```


```bash
scp aduckwo4@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/1_fastqc/multiqc_report.html ~/Downloads

#scp: copies the MultiQC report to the computer
#~/Downloads: saves the report in the Downloads folder
```
### Trimming
Read trimming was not performed because the trimming was unnecessary for this dataset. Therefore, the raw sequencing reads were used for the subsequent STAR alignment. The raw read FastQC results were summarized using MultiQC.

### Results

MultiQC report path and name: /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/1_fastqc/multiqc_report.html


| Sample | Read | Dups (%) | GC (%) | Seqs (millions) |
|---|---|---|---|---|
| Col_0h_rep1 | R1 | 56.5 | 46.0 | 26.0 |
| Col_0h_rep1 | R2 | 67.9 | 46.0 | 26.0 |
| Col_0h_rep2 | R1 | 51.9 | 46.0 | 26.4 |
| Col_0h_rep2 | R2 | 68.7 | 46.0 | 26.4 |
| Col_0h_rep3 | R1 | 51.6 | 46.0 | 24.9 |
| Col_0h_rep3 | R2 | 67.8 | 46.0 | 24.9 |
| Col_3h_rep1 | R1 | 55.6 | 46.0 | 26.9 |
| Col_3h_rep1 | R2 | 67.5 | 46.0 | 26.9 |
| Col_3h_rep2 | R1 | 52.7 | 46.0 | 28.5 |
| Col_3h_rep2 | R2 | 69.1 | 46.0 | 28.5 |
| Col_3h_rep3 | R1 | 52.5 | 46.0 | 25.1 |
| Col_3h_rep3 | R2 | 67.6 | 46.0 | 25.1 |

The MultiQC results showed that all six samples had similar sequencing depths, ranging from approximately 24.9 to 28.5 million reads per FASTQ file. GC content was consistent at 46% across all samples. Sequence duplication ranged from 51.6% to 69.1%, with R2 consistently showing higher duplication than R1. This may be due to highly expressed genes producing repeated sequences, which is common in RNA-Seq data. Overall, the samples had relatively consistent sequencing characteristics, with no major differences between the 0h control and 3h cold-stressed groups based on these summary statistics.
