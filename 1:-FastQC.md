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
scp aduckwo4@login1.isaac.utk.edu:/lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/1_fastqc/multiqc_report.html ~/Downloads

#scp: copies the MultiQC report to the computer
#~/Downloads: saves the report in the Downloads folder
```

### Results
MultiQC report path and name: /lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/1_fastqc/multiqc_report.html

