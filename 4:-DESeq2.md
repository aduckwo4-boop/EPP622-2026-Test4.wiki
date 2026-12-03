On ISAAC Terminal
```bash
mkdir 4_deseq2
#mkdir: creates a new directory for DESeq2 analysis
```

In ISAAC Open On Demand

```bash
#Lets tell R where to find all the packages then load them all up
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))
library(tidyverse)
library(tximport)
library(GenomicFeatures)
library(txdbmaker)
library(pheatmap)
library(DESeq2)
library(apeglm)
library(EnhancedVolcano)
library(ggpubr)
library(pheatmap)

# checked and had to set wd
getwd()
setwd("/lustre/isaac24/proj/UTK0505/aduckwo4/rnaseq/4_deseq2")

#.libPaths: specifies where R looks for installed packages
#library: loads the packages needed for RNA-seq analysis and visualization
#getwd: displays the current working directory
#setwd: changes the working directory to the DESeq2 folder
```
Load counts, metadata, and create deseq objects
```bash
# Find our counts files
count_files <- list.files("../3_featureCounts", pattern = "\\.counts\\.txt$",
                          full.names = TRUE)

# derive clean sample names from file names (strip path + suffix)
sample_names <- sub("\\.+counts\\.txt$", "", basename(count_files))
sample_names

# featureCounts output format:
#   line 1  = "# Program:featureCounts ..." comment (skip with comment.char)
#   header  = Geneid, Chr, Start, End, Strand, Length, <bam path>  (one sample per file)
# We only need the Geneid (col 1) and the count column (last column, named
# after the bam file path used in the featureCounts command).
count_list <- lapply(count_files, function(f) {
  tab <- read.table(f, header = TRUE, sep = "\t", row.names = 1,
                    comment.char = "#", check.names = FALSE)
  tab[[ncol(tab)]]          # last column = counts for this sample's bam
})

count_matrix <- as.data.frame(count_list)
colnames(count_matrix) <- sample_names

# gene ids (same order/genes across all featureCounts files)
gene_ids <- rownames(read.table(count_files[1], header = TRUE, sep = "\t",
                                row.names = 1, comment.char = "#",
                                check.names = FALSE))
rownames(count_matrix) <- gene_ids

# make sure counts are integers for DESeq2
count_matrix[] <- lapply(count_matrix, as.integer)

head(count_matrix)

# build metadata directly from sample names, e.g. "Col_0h_rep1"
samples <- data.frame(
  sample_id = sample_names,
  time      = sub("^Col_(0h|3h)_rep[0-9]+$", "\\1", sample_names),
  replicate = sub("^Col_(0h|3h)_rep([0-9]+)$", "\\2", sample_names)
)

# convert fields to factors; set "0h" as the reference level
samples$time      <- factor(samples$time, levels = c("0h", "3h"))
samples$replicate <- factor(samples$replicate)

# sanity check: sample order in metadata must match count matrix columns
stopifnot(all(samples$sample_id == colnames(count_matrix)))
samples

#list.files: finds the featureCounts output files
#full.names: includes the directory path for each file
#basename: removes the directory path from filenames
#gsub: removes the specified text from sample names
#lapply: applies a function to each count file
#read.table: imports the tab-delimited featureCounts files
#header: indicates that the first non-comment line contains column names
#row.names: uses gene IDs as row names
#comment.char: skips lines beginning with #
#check.names: preserves original column names
#ncol: returns the number of columns
#as.data.frame: combines the count columns into a data frame
#colnames: assigns sample names to the columns
#rownames: assigns gene IDs to the rows
#as.integer: converts counts into integers
#head: displays the first six rows
#data.frame: creates the sample metadata table
#sub: extracts treatment time and replicate numbers from sample names
#factor: converts variables into categorical factors
#levels: sets 0h as the reference treatment
#stopifnot: checks that sample names match between metadata and count matrix
```

Build the DESeq2 object
```bash
dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData   = samples,
  design    = ~ time
)

dds <- DESeq(dds)
# plot dispersion
plotDispEsts(dds)
# https://bioconductor.org/packages/devel/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#dispersion-plot-and-fitting-alternatives
#DESeqDataSetFromMatrix: creates a DESeq2 dataset from the count matrix and metadata
#countData: specifies the raw gene count matrix
#colData: specifies the sample metadata
#design: identifies treatment time as the variable being tested
#DESeq: performs normalization, dispersion estimation, and differential expression testing
#plotDispEsts: plots gene dispersion estimates against mean normalized counts
```

Summarize results
```bash
# our simple model lets us make a very simple results object
res <- results(dds)

head(res)
summary(res)

# order the results by smallest padj, then largest absolute log change
res_ord <- res[order(res$padj, -abs(res$log2FoldChange)),]

# save the file
write.csv(res_ord, file="star_featurecounts_results.csv")

# get a list of the groupings (to use in contrasts if > 2 groups are in your design)
resultsNames(dds)

# perform variance stabilization transformation (move data to a scale less influenced by highly expressed genes)
vsd <- vst(dds)

# plot a PCA using the vst object, color groups by time (0 vs. 3 hours)
plotPCA(vsd, intgroup = c("time"))

# create a contrast with alpha cutoff (first list item is condition from samples object)
res_time <- results(dds, alpha = 0.05, contrast = c("time", "3h", "0h"))

# make a MA plot of differential expression
plotMA(res_time, ylim=c(-12,12))

# now create a contrast in the opposite direction
res_time <- results(dds, alpha = 0.05, contrast = c("time", "0h", "3h"))

# does the MA plot look identical?
plotMA(res_time, ylim=c(-12,12))

# manually filter the file down to desired padj level...
res_sig <- as.data.frame(res[ which(res$padj < 0.05),])

# ...and sort based on log2fold values ()
res_sig <- res_sig[order(res_sig$padj, -abs(res_sig$log2FoldChange)),]

# write the significant results to file
write.csv(res_sig, file="star_featurecounts_sig_results.csv")

# make a detailed volcano plot
EnhancedVolcano(res, x = 'log2FoldChange',
                lab = row.names(res),
                pCutoff = 1e-100,
                FCcutoff = 2,
                y = 'padj',)

# Lots of possible adjustments, see https://bioconductor.org/packages/3.23/bioc/vignettes/EnhancedVolcano/inst/doc/EnhancedVolcano.html#modify-cut-offs-for-log2fc-and-p-value-specify-title-adjust-point-and-label-size

# create a plot for a single gene using the normalized counts
plotCounts(dds, gene="gene-AT4G25480", intgroup="time")

# these can get far more complex, e.g. https://www.ncbi.nlm.nih.gov/core/lw/2.0/html/tileshop_pmc/tileshop_pmc_inline.html?title=Click%20on%20image%20to%20zoom&p=PMC3&id=7059448_fpls-11-00180-g001.jpg

# create a heatmap using the vst object from above (top 20 genes based on log2foldChange)
top_genes <- rownames(res_sig)[head(order(res_sig$padj, -abs(res_sig$log2FoldChange)), 20)]
mat <- assay(vsd)[top_genes, ]
mat <- mat - rowMeans(mat)
mat <- data.frame(mat)

pheatmap(mat, cluster_rows=TRUE, show_rownames=TRUE,
         cluster_cols=TRUE)

#results: extracts differential expression results from the DESeq2 model
#head: displays the first six rows of results
#summary: summarizes differential expression results
#order: sorts genes by adjusted p-value and absolute log2 fold change
#abs: calculates the absolute value of log2 fold change
#write.csv: saves results as a CSV file
#resultsNames: displays the available model coefficients
#vst: performs variance stabilizing transformation
#plotPCA: creates a PCA plot to examine sample clustering
#alpha: specifies the adjusted p-value significance threshold
#contrast: specifies which treatment groups are compared
#plotMA: plots mean expression against log2 fold change
#ylim: sets the vertical axis limits
#which: identifies genes meeting the significance threshold
#as.data.frame: converts significant results into a data frame
#EnhancedVolcano: creates a volcano plot of differential expression
#pCutoff: specifies the p-value cutoff used to highlight genes
#FCcutoff: specifies the log2 fold change cutoff used to highlight genes
#plotCounts: plots normalized expression counts for a selected gene
#top_genes: selects the top 20 significant genes
#assay: extracts transformed expression values from the DESeq2 object
#rowMeans: calculates the mean expression for each gene
#pheatmap: creates a heatmap of gene expression
#cluster_rows: clusters genes based on expression patterns
#show_rownames: displays gene IDs on the heatmap
#cluster_cols: clusters samples based on expression patterns
```

Interactive Plot
```bash
plotMA(res_time, ylim=c(-12,12))

# run this, then click on a point on the plot, be sure to hit "Finish" in the upper right of the plot
idx <- identify(res$baseMean, res$log2FoldChange)

# now see the gene name of that point
rownames(res)[idx]

#plotMA: creates an MA plot of differential expression results
#identify: allows selection of individual points on a plot
#baseMean: represents the mean normalized expression across samples
#log2FoldChange: represents the change in expression between treatments
#rownames: retrieves the gene ID of the selected point
#idx: stores the index of the selected gene
```

### Results
DESeq2 Summary Table

| Gene ID | baseMean | log2FoldChange | lfcSE | stat | pvalue | padj |
|---|---|---|---|---|---|---|
| gene-AT4G25470 | 16302.832 | 9.487003 | 0.22790144 | 41.62766 | 0 | 0 |
| gene-AT1G11210 | 3600.185 | 7.407336 | 0.14243025 | 52.00676 | 0 | 0 |
| gene-AT1G76650 | 3287.387 | 6.795399 | 0.12779128 | 53.17576 | 0 | 0 |
| gene-AT5G37260 | 14588.909 | 6.015619 | 0.06467872 | 93.00769 | 0 | 0 |
| gene-AT1G22570 | 2432.657 | 5.698948 | 0.11884530 | 47.95266 | 0 | 0 |
| gene-AT1G27730 | 2691.111 | 5.546158 | 0.10966621 | 50.57308 | 0 | 0 |
| gene-AT1G51090 | 2113.962 | 5.527017 | 0.12732336 | 43.40930 | 0 | 0 |
| gene-AT1G07135 | 1614.146 | 5.491190 | 0.13293964 | 41.30589 | 0 | 0 |
| gene-AT4G29780 | 4741.844 | 5.411149 | 0.09116326 | 59.35669 | 0 | 0 |
| gene-AT5G20230 | 4272.075 | 5.229719 | 0.08700147 | 60.11070 | 0 | 0 |

PCA
<img width="1628" height="816" alt="B886D104-0C5D-4B4F-B164-EF3A6C988FED" src="https://github.com/user-attachments/assets/a1c4fc1e-b204-4b02-a793-ac15127934c3" />

MA
<img width="1380" height="812" alt="D835923A-7C3F-41EA-B428-79E773883E85" src="https://github.com/user-attachments/assets/d482d451-bf8b-4f12-b18b-7f26b89594ba" />

Volcano Plot
<img width="1386" height="1232" alt="7D8A7FA3-3F8F-40FA-8CD1-60D733D49EA4" src="https://github.com/user-attachments/assets/452acc09-6da5-4086-b6de-10aae667ea6d" />

Heat Map
<img width="1386" height="1232" alt="79D44635-F966-463A-BF6F-F80EE62E8A46" src="https://github.com/user-attachments/assets/49f26c1e-7bc6-4197-9d42-6fa5ae62007b" />

**Differential Expression Table:** DESeq2 identified 8,131 significantly differentially expressed genes (adjusted p-value < 0.05), including 4,286 upregulated and 3,845 downregulated genes. The top 10 genes all showed strong positive log2 fold changes, indicating increased expression after 3 hours of cold exposure.

**PCA Plot:** The 0h and 3h samples formed distinct clusters, with PC1 explaining 96% of the variation. This suggests that cold treatment was the primary source of variation, with no obvious outlier replicates.

**MA Plot:** Most genes clustered near a log2 fold change of zero, while numerous genes showed significant positive or negative expression changes across a range of normalized counts.

**Volcano Plot:** Genes exhibited both increased and decreased expression following cold exposure, with several showing large fold changes and strong statistical significance. The plot used a more stringent adjusted p-value cutoff (1e-100) than the main analysis.

**Heatmap:** The top 20 differentially expressed genes clearly separated the 0h and 3h samples. Most showed higher expression after cold exposure, while AT1G04770 showed higher expression in the control samples.