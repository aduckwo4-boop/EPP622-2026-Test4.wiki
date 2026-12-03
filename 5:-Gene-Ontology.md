### Gene Ontology
Using ISAAC on Demand

```bash
# Manually tell RStudio Server where to find the pre-installed R Packages
.libPaths(c("/lustre/isaac24/proj/UTK0505/module4_rnaseq_data/R"))

# Load up the packages
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(pathview)
library(DOSE)
library(gage)
library(pathview)
library("org.At.tair.db", character.only = TRUE)
library(AnnotationDbi)
library(dplyr)

# create a workding directory
setwd("/lustre/isaac24/proj/UTK0505/mstaton1/rnaseq/4_deseq2")

# confirm you've loaded up the Arabidopsis Database for GO
keytypes(org.At.tair.db)

#.libPaths: specifies where R looks for installed packages
#library: loads packages needed for enrichment analysis, annotation, and visualization
#setwd: changes the working directory to the DESeq2 results folder
#keytypes: displays the available gene identifier types in the Arabidopsis database
```

Import DGE data
Add gene name and description

```bash
# open the full results file from previous lab
df = read.csv("star_featurecounts_results.csv", header=TRUE)

# rename the former row variable (called X by default) to "gene"
names(df)[names(df) == "X"] <- "gene"

# make a new gene names column ("Name") by stripping off the "gene-" prefix using gsub function
df$Name <- sub("^gene-", "", df$gene)


df <- merge(df, symbols, by.x = "Name", by.y = "TAIR", all.x = TRUE)

anno <- AnnotationDbi::select(
  org.At.tair.db,
  keys      = unique(df$Name),
  keytype   = "TAIR",
  columns   = c("SYMBOL", "GENENAME")
) %>%
  group_by(TAIR) %>%
  summarise(
    gene_name        = paste(unique(na.omit(SYMBOL)), collapse = "; "),
    gene_description = paste(unique(na.omit(GENENAME)), collapse = "; "),
    .groups = "drop"
  )

df <- merge(df, anno, by.x = "Name", by.y = "TAIR", all.x = TRUE, sort = FALSE)
df <- df[order(df$padj), ]  # or match back to your original order if preferred

# replace empty strings (no annotation found) with NA
df$gene_name[df$gene_name == ""] <- NA
df$gene_description[df$gene_description == ""] <- NA

## we need the symbols too
symbols <- AnnotationDbi::select(
  org.At.tair.db,
  keys     = df$Name,
  keytype  = "TAIR",
  columns  = c("SYMBOL")
) %>%
  group_by(TAIR) %>%
  summarise(symbol = paste(unique(na.omit(SYMBOL)), collapse = "; "), .groups = "drop")

df <- merge(df, symbols, by.x = "Name", by.y = "TAIR", all.x = TRUE)

write.csv(df, "star_featurecounts_results_annotated.csv", row.names = FALSE)

# AT5G51990 CBF4
# AT4G25480 CBF3
# AT4G25470 CBF2
# AT4G25490 CBF1
# AT2G42530 COR15B
# AT5G42900 COR27
# AT4G33980 COR28
# AT5G52310 COR78
# AT2G42540 COR15
# AT5G15970 COR6
# AT1G20440 COR47

#read.csv: imports the DESeq2 results from a CSV file
#header: indicates that the first row contains column names
#names: retrieves or modifies column names
#sub: removes the gene- prefix from gene identifiers
#AnnotationDbi::select: retrieves gene annotations from the Arabidopsis database
#keys: specifies the gene identifiers to look up
#unique: removes duplicate gene identifiers
#keytype: specifies the identifier type used for annotation
#columns: specifies which annotation fields to retrieve
#group_by: groups annotation records by TAIR gene identifier
#summarise: combines multiple annotations into one row per gene
#paste: combines multiple gene names or descriptions
#na.omit: removes missing annotation values
#merge: joins gene annotations with differential expression results
#all.x: keeps all genes from the original results table
#sort: controls whether the merge automatically sorts rows
#order: sorts genes by adjusted p-value
#write.csv: saves the annotated differential expression results
```

Process df into a list of genes with log fold changes
```bash
# manually make a list of the log2fold change values only
l2f_gene_list <- df$log2FoldChange
length(l2f_gene_list)

# make this a named list by adding the Name column (in same order as list we just made)
names(l2f_gene_list) <- df$Name

# remove any missing genes from our list
gene_list<-na.omit(l2f_gene_list)
length(l2f_gene_list)

# sort the list from greatest to least log2fold change values (this is critical!)
gene_list = sort(gene_list, decreasing = TRUE)


#log2FoldChange: represents the change in gene expression between treatments
#length: returns the number of values in the gene list
#names: assigns TAIR gene identifiers to log2 fold change values
#na.omit: removes genes with missing log2 fold change values
#sort: arranges genes by log2 fold change
#decreasing: sorts values from largest to smallest
```

GO approach
```bash
# we want to see if GO terms found in our genes tend to cluster near the top or bottom of our list (recall we just sorted it)
# ont = "ALL" means we want biological, molecular, and cellular terms
# min and max GSS (gene set size) determine how small and large clusters of terms to
# the minGSS value here is rather low, but we have a stringent pvalueCutoff and use multiple testing correction (pAdjustMethod)

gsea <- gseGO(geneList=gene_list,
              ont ="ALL",
              keyType = "TAIR",
              minGSSize = 10,
              maxGSSize = 1000,
              pvalueCutoff = 0.01,
              verbose = TRUE,
              OrgDb = org.At.tair.db,
              pAdjustMethod = "BH")

dotplot(gsea, showCategory=10, split=".sign") + facet_grid(.~.sign)

# optional, but useful, plots
ridgeplot(gsea) + labs(x = "enrichment distribution")

# for (i in 1:5) {
#   p <- gseaplot(gsea, by = "all", title = gsea$Description[i], geneSetID = i)
#   print(p)
# }
#
# # grab a few terms and pull any relevant literature to show trends in findings
# terms <- gsea$Description[1:4]
# pmcplot(terms, 2010:2026, proportion=FALSE)
#gseGO: performs Gene Ontology gene set enrichment analysis
#geneList: specifies the ranked list of genes and their log2 fold changes
#ont: selects GO categories; ALL includes BP, MF, and CC
#keyType: identifies TAIR as the gene identifier format
#minGSSize: sets the minimum number of genes in a tested GO term
#maxGSSize: sets the maximum number of genes in a tested GO term
#pvalueCutoff: specifies the significance cutoff for enrichment results
#verbose: controls whether progress messages are displayed
#OrgDb: specifies the Arabidopsis annotation database
#pAdjustMethod: applies Benjamini-Hochberg multiple testing correction
#dotplot: visualizes enriched GO terms
#showCategory: limits the number of categories displayed
#split: separates positively and negatively enriched terms
#facet_grid: displays enrichment groups in separate panels
#ridgeplot: displays the distribution of ranked gene values within enriched terms
#labs: changes plot axis labels
#gseaplot: creates an enrichment plot for an individual GO term
#pmcplot: plots publication trends for selected terms
```

KEGG approach
```bash
kegg_species <- clusterProfiler:::kegg_species_data()
ath <- search_kegg_organism("ath", by='kegg_code')

# over-representation test (only uses gene names)
res_sig = subset(df, abs(df$log2FoldChange) > 2)
res_sig = subset(res_sig, res_sig$padj < 0.05)
gene <- res_sig$Name
length(gene)
"AT4G25480" %in% gene

kk <- enrichKEGG(gene,
                 organism="ath",
                 pvalueCutoff=0.05,
                 pAdjustMethod="BH")
head(kk)

# let's look at the top two hits
# green means the gene is in "ath" set, and red means it is in our enriched set
browseKEGG(kk, 'ath04075')
browseKEGG(kk, 'ath04626')

# gseKEGG gene set enrichment analysis (gsea) (takes in log2FC with gene names)
kk2 <- gseKEGG(geneList      = gene_list,
               organism      = "ath",
               pvalueCutoff  = 0.05,
               verbose       = FALSE,
               pAdjustMethod = "fdr")

summary(as.data.frame(kk2))
dotplot(kk2, showCategory=10, split=".sign") + facet_grid(.~.sign)

#kegg_species_data: retrieves KEGG organism information used internally by clusterProfiler
#search_kegg_organism: searches for an organism in the KEGG database
#subset: filters genes based on specified conditions
#abs: calculates the absolute log2 fold change
#length: counts the number of selected genes
#%in%: checks whether a particular gene is present in the selected list
#enrichKEGG: performs KEGG pathway over-representation analysis
#organism: specifies Arabidopsis thaliana using the KEGG code ath
#pvalueCutoff: specifies the enrichment significance threshold
#pAdjustMethod: specifies the multiple testing correction method
#head: displays the first enrichment results
#browseKEGG: opens a KEGG pathway visualization with enriched genes highlighted
#gseKEGG: performs ranked gene set enrichment analysis using KEGG pathways
#geneList: provides the ranked gene list with log2 fold changes
#verbose: controls the display of progress messages
#summary: summarizes the KEGG enrichment results
#as.data.frame: converts the enrichment results into a data frame
#dotplot: visualizes enriched KEGG pathways
#showCategory: limits the number of pathways displayed
#split: separates enrichment results by direction
#facet_grid: creates separate panels for enrichment directions
```

Work-around for kegg ath database not importing by default
```bash
korg <- cbind("ktax.id" = "T00041", "tax.id" = "3702", "kegg.code" = "ath",
              "scientific.name" = "Arabidopsis thaliana", "common.name" = "thale cress",
              "entrez.gnodes" = "1", "kegg.geneid" = "816394", "ncbi.geneid" = "816394",
              "ncbi.proteinid" = "NP_001325249.1 ", "uniprot" = "A0A178VXX1")

pathview(gene.data  = gene_list,
         pathway.id = "ath04075",
         species    = "ath")

#cbind: combines values into a matrix containing KEGG organism information
#pathview: generates a pathway diagram with gene expression data
#gene.data: supplies the ranked gene expression values
#pathway.id: identifies the KEGG pathway to visualize
#species: specifies Arabidopsis thaliana
```

### Results
<img width="700" height="1000" alt="DA5D1E3A-9576-40B1-B117-0EF6E3F9BED9" src="https://github.com/user-attachments/assets/8f78ef27-bc25-431c-8cd5-9021062fbbaa" />
<img width="700" height="1000" alt="2F8C3866-8673-423A-ADCB-81AC9318D400" src="https://github.com/user-attachments/assets/a62a5dbb-bbc1-4eda-92d9-e3d17a78887b" />
<img width="700" height="1000" alt="FDEB6D52-5AFC-4F62-8C9F-66F5C868DCEA" src="https://github.com/user-attachments/assets/7e790929-5a9e-4002-9e46-ba3823854c45" />

<img width="1000" height="500" alt="7A37A0E0-D601-445C-AB46-1671448A40CC" src="https://github.com/user-attachments/assets/9e0a7069-887b-4916-95ec-f17d7a68af36" />
<img width="1000" height="500" alt="2B855178-7A00-4B89-9578-B7CFF476CCD4" src="https://github.com/user-attachments/assets/d6594ec4-453d-4ae0-ae56-c887a34d4699" />
<img width="1000" height="500" alt="748A57B4-2163-4BA2-91F4-1A287430F4AD" src="https://github.com/user-attachments/assets/cb157531-1ded-4c37-ba16-22ab0c00f2a0" />
<img width="1000" height="500" alt="602F4181-4E1E-4B3F-9C59-EA56F289436E" src="https://github.com/user-attachments/assets/102b927c-6331-4772-be49-51f783441188" />
<img width="1000" height="500" alt="182894A8-6E94-44E6-9E0D-F58C510A36C1" src="https://github.com/user-attachments/assets/238269f2-e4d5-4a99-a74b-9c8afe54fd08" />
<img width="1000" height="1000" alt="4973AC22-697F-47C1-B735-8B4677ABFD90" src="https://github.com/user-attachments/assets/16f6c808-146c-4c09-a774-231e526b314e" />


GO Dot Plot: Gene Ontology analysis identified enrichment of cold acclimation, response to cold, hypoxia, oxygen-related stress responses, and circadian rhythm in the activated group. Glucosinolate biosynthesis, sulfur metabolism, and ribosome-related processes were enriched in the suppressed group.

GO Ridge Plot: The ridge plot showed that genes involved in cold acclimation, hypoxia responses, and circadian rhythm tended to have positive log2 fold changes, while genes associated with glucosinolate biosynthesis and sulfur-related processes tended toward negative fold changes.

KEGG Dot Plot: KEGG analysis identified enrichment of plant-pathogen interaction, galactose metabolism, and plant circadian rhythm in the activated group. DNA replication, mismatch repair, and several metabolic pathways were enriched in the suppressed group.

GSEA Enrichment Plots: The individual enrichment plots showed strong positive enrichment for cold acclimation, response to hypoxia, cellular response to hypoxia, and responses to decreased oxygen levels. Cold acclimation had a particularly high enrichment score of approximately 0.7, supporting increased expression of cold-response genes after 3 hours of cold exposure.

<img width="1308" height="1390" alt="ath04626_20261203_171207" src="https://github.com/user-attachments/assets/c1261d06-77a5-4d12-b3c9-ab866dc05dac" />
<img width="1095" height="1726" alt="ath04075_20261203_171210" src="https://github.com/user-attachments/assets/7b012525-6e6a-4f35-9b5e-55a4df11773c" />

Plant-Pathogen Interaction (ath04626): The pathway diagram highlights genes involved in plant defense signaling, including calcium signaling, MAP kinase pathways, and transcriptional regulation. This suggests that cold exposure may influence genes shared between environmental stress responses and plant defense mechanisms.

Plant Hormone Signal Transduction (ath04075): The diagram highlights genes involved in several hormone signaling pathways, including auxin, abscisic acid, ethylene, and jasmonic acid. These results suggest that cold exposure may affect hormonal regulation of plant growth and stress responses.
