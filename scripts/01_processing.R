library(tximportData)
library(tximport)
library(DESeq2)
library(vsn)
library(RColorBrewer)
library(pheatmap)

#Load in salmon data from in vitro chp data
salmon_files <- list.files("~/Documents/ÖverbyLab/chp_in_vitro/data/", full.names = TRUE, recursive = TRUE)

#Get the tx to gene file that salmon outputs to convert transcripts to genes
tx_to_gene <- read.delim("~/Documents/ÖverbyLab/chp_in_vitro/salmon_tx2gene.tsv",
                         header=FALSE)

colnames(tx_to_gene) = c('TXNAME', 'GENEID', 'GENE_SYMBOL')
gene_id_symbol <- tx_to_gene[c('GENEID', 'GENE_SYMBOL')] %>% distinct()

#Import counts
#Converting to gene symbol rather than gene id
tx_to_symbol <- tx_to_gene[c('TXNAME', 'GENE_SYMBOL')]
txi <- tximport(salmon_files, type = "salmon", tx2gene = tx_to_symbol)
head(txi$counts)

#Read in metadata
meta_dat <- read.delim("~/Documents/ÖverbyLab/chp_in_vitro/REPORTS/A.Overby_25_01_sample_info.txt", header=TRUE)
meta_dat <- meta_dat[c(1,2)]

meta_dat$group <- gsub(x = meta_dat$User.ID, pattern = "[0-9]+", replacement = '')

#Create deseq object
dds <- DESeqDataSetFromTximport(txi, meta_dat, ~group)

#Prefilter data
smallestGroupSize <- 3
keep <- rowSums(counts(dds) >= 10) >= smallestGroupSize
dds <- dds[keep,]

#Transform values and view data
vsd <- vst(dds, blind=FALSE)
ntd <- normTransform(dds)

meanSdPlot(assay(ntd))
meanSdPlot(assay(vsd))

#Sample distnace matrix
sampleDists <- dist(t(assay(vsd)))

sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- (vsd$User.ID)
colnames(sampleDistMatrix) <-vsd$User.ID
colors <- colorRampPalette( rev(brewer.pal(9, "Blues")) )(255)
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists,
         clustering_distance_cols=sampleDists,
         col=colors)

#PCA
plotPCA(vsd, intgroup=c("group"))

#Extract genes driving PCA
# calculate the variance for each gene
rv <- rowVars(assay(vsd))

# select 500 top variance genes
select <- order(rv, decreasing=TRUE)[seq_len(min(500, length(rv)))]

# perform a PCA on the data in assay(x) for the selected genes
pca <- prcomp(t(assay(vsd)[select,]))

# Loadings for the first two PCs.
loadings <- pca$rotation[, seq_len(2)]
loadings %>% as.data.frame() %>% 
  rownames_to_column(var = 'GENEID') %>% 
  dplyr::arrange(desc(PC1))

#DEG Analysis
dds$group <- factor(dds$group, levels = c('M', 'Lo', 'Hi'))
dds <- DESeq(dds)
resultsNames(dds)

#Assign column names for data
colnames(dds) <- dds$User.ID
colnames(vsd) <- vsd$User.ID

#saveRDS(dds, file = '~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_dds.RDS')
#saveRDS(vsd, file = '~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_vsd.RDS')
