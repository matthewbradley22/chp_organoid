library(fgsea)
library(ggplot2)
library(DESeq2)
library(msigdb)
library(ExperimentHub)

#Load in data from 01_processing.R
dds <- readRDS('~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_dds.RDS') 
vsd <- readRDS('~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_vsd.RDS') 

#Get the tx to gene file that salmon outputs to convert transcripts to genes
tx_to_gene <- read.delim("~/Documents/ÖverbyLab/chp_in_vitro/salmon_tx2gene.tsv",
                         header=FALSE)

colnames(tx_to_gene) = c('TXNAME', 'GENEID', 'GENE_SYMBOL')
gene_id_symbol <- tx_to_gene[c('GENEID', 'GENE_SYMBOL')] %>% distinct()


# - - - - - - - - - - - - - - - - - - 
#### GSEA analyses of comparisons ####
# - - - - - - - - - - - - - - - - - - 

#Mock vs Lo
res_m_l <- results(dds, contrast = c('group', 'Lo', 'M')) %>% 
  as.data.frame() %>% 
  dplyr::arrange(desc(log2FoldChange))

#Make list of ranks for fgsea
ranks <- res_m_l$log2FoldChange
names(ranks) <- rownames(res_m_l)

#Get pathways from msigdb
eh = ExperimentHub()
query(eh , 'msigdb')$title
query(eh , 'msigdb.v7.5.1.hs.SYM')

#Get latest version data with gene symbols
msig_human_dat <- eh[['EH8296']]

#The "H" pathways are hallmark gene sets
human_pathways <- subsetCollection(msig_human_dat, 'h')
human_pathways_formatted <- geneIds(human_pathways)

#Run gsea
fgseaRes <- fgsea(pathways = examplePathways, 
                  stats    = ranks,
                  minSize  = 15,
                  maxSize  = 500)



