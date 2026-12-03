Welcome to the EPP622-2026-Test4 wiki!

## EPP622 Test 4: RNASeq

Your Name: Alexandra Duckworth

Server: /lustre/isaac24/proj/UTK0505/aduckwo4/

Repository URL: https://github.com/aduckwo4-boop/EPP622-2026-Test4/wiki

## Option 1: RNASeq

I chose Option 1 for Exam 4, which involves completing an RNA-Seq differential expression analysis using Arabidopsis thaliana sequencing data.

## Setup

```bash
cd /lustre/isaac24/proj/UTK0505/aduckwo4
mkdir rnaseq
cd rnaseq
#cd: changes to specified directory
#mkdir: creates a new directory
```

## Workflow
FastQC: Assess raw sequencing read quality and summarize the results with MultiQC.

STAR: Align sequencing reads to the Arabidopsis reference genome.

Counting Reads: Quantify reads associated with annotated genes using featureCounts.

DESeq2: Identify genes differentially expressed between normal and cold-stressed samples.

Gene Ontology: Examine the biological functions associated with differentially expressed genes.

Reflection: Interpret the results, evaluate data quality, and discuss limitations of the analysis.

