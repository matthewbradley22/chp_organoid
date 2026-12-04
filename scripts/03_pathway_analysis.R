library(fgsea)
library(ggplot2)
library(DESeq2)
library(msigdb)
library(ExperimentHub)

#Load in data from 01_processing.R
dds <- readRDS('~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_dds.RDS') 
vsd <- readRDS('~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_vsd.RDS') 

# - - - - - - - - - - - - - - - - - - 
#### GSEA analyses of comparisons ####
# - - - - - - - - - - - - - - - - - - 

#Mock vs Lo
res_m_l <- results(dds, contrast = c('group', 'Lo', 'M')) %>% 
  as.data.frame() %>% 
  dplyr::arrange(desc(log2FoldChange))

#Mock vs hi 
res_m_h <- results(dds, contrast = c('group', 'Hi', 'M')) %>% 
  as.data.frame() %>% 
  dplyr::arrange(desc(log2FoldChange))

#Make list of ranks for fgsea
ranks_m_l <- res_m_l$log2FoldChange
names(ranks_m_l) <- rownames(res_m_l)

ranks_m_h <- res_m_h$log2FoldChange
names(ranks_m_h) <- rownames(res_m_h)

#Get pathways from msigdb using ExperimentHub
eh = ExperimentHub()

#query(eh , 'msigdb')$title
#query(eh , 'msigdb.v7.5.1.hs.SYM')

#Get latest version data with gene symbols
msig_human_dat <- eh[['EH8296']]

#The "H" pathways are hallmark gene sets

human_pathways <- subsetCollection(msig_human_dat, 'h')

human_pathways_formatted <- geneIds(human_pathways)

#Run gsea
fgsea_m_l <- fgsea(pathways = human_pathways_formatted, 
                  stats    = ranks_m_l,
                  minSize  = 15,
                  maxSize  = 500)

head(fgsea_m_l[order(pval), ])

fgsea_m_h <- fgsea(pathways = human_pathways_formatted, 
                   stats    = ranks_m_h,
                   minSize  = 15,
                   maxSize  = 500)

fgsea_m_h[order(pval),][1,]$leadingEdge

head(fgsea_m_h[order(pval), ], n = 10) %>% 
  as.data.frame() %>% 
  ggplot(aes(x = -log10(padj), y = reorder(pathway, -log(padj))))+
  geom_bar(stat = 'identity')+
  theme_classic() +
  geom_vline(xintercept = -log10(0.05), linetype = 'dotted') +
  ylab('')

#Look at GO:BP pathways
human_pathways_c5 <- subsetCollection(msig_human_dat, 'c5')
human_pathways_formatted_c5 <- geneIds(human_pathways_c5)

#High vs mock
fgsea_m_h_c5 <- fgsea(pathways = human_pathways_formatted_c5, 
                   stats    = ranks_m_h,
                   minSize  = 15,
                   maxSize  = 500)

fgsea_m_h[grep('GOBP', fgsea_m_h_c5$pathway)] %>% 
  dplyr::arrange(padj) %>% 
  as.data.frame() %>% 
  head(n = 8) %>% 
  ggplot(aes(x = -log10(padj), y = reorder(pathway, -log(padj))))+
  geom_bar(stat = 'identity')+
  theme_classic() +
  geom_vline(xintercept = -log10(0.05), linetype = 'dotted') +
  ylab('')

#Low vs mock
fgsea_m_l <- fgsea(pathways = human_pathways_formatted_c5, 
                   stats    = ranks_m_l,
                   minSize  = 15,
                   maxSize  = 500)


