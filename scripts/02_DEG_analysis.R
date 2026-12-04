library(DESeq2)
library(dplyr)
library(ggplot2)
library(tibble)
library(tidyr)
source('~/Documents/ÖverbyLab/chp_in_vitro/scripts/project_functions.R')

#Load in data from 01_processing.R
dds <- readRDS('~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_dds.RDS') 
vsd <- readRDS('~/Documents/ÖverbyLab/chp_in_vitro/r_data/chp_vsd.RDS') 

# - - - - - - - - - - - - - - - - - - 
#### DEG analysis between groups ####
# - - - - - - - - - - - - - - - - - - 

#Mock vs Lo
res_m_l <- results(dds, contrast = c('group', 'Lo', 'M'))

sig_m_l <- res_m_l %>% as.data.frame() %>% 
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1) %>% 
  dplyr::arrange(padj)


plotCounts(dds, gene = 'RP11-480I12.9', intgroup = 'group', returnData = TRUE) %>% 
  ggplot(aes(x = group, y = count))+
  geom_point() + 
  ggtitle('RP11-480I12.9') +
  theme_classic()

#Mock vs high
res_m_h <- results(dds, contrast = c('group', 'Hi', 'M'))

sig_m_h <- res_m_h %>% as.data.frame() %>% 
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1)

sig_m_h_sorted <- sig_m_h %>% rownames_to_column(var = 'gene')

#Plot significant genes
plot_multiple_genes_mean(vsd, sig_m_h_sorted$gene)

#Hi vs Lo
res_h_l <- results(dds, contrast = c('group', 'Hi', 'Lo'))

sig_h_l <- res_h_l %>% as.data.frame() %>% 
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) > 1)

sig_h_l %>% rownames_to_column(var = 'GENEID') %>% 
  dplyr::left_join(gene_id_symbol, by = 'GENEID')%>% 
  dplyr::arrange(padj)

plotCounts(dds, gene = 'FUT7', intgroup = 'group', returnData = TRUE) %>% 
  ggplot(aes(x = group, y = count))+
  geom_point() + 
  ggtitle('FUT7') +
  theme_classic()

# - - - - - - - - - - - - - - 
#### Tight junction genes ####
# - - - - - - - - - - - - - - 

cldn_genes <-c(paste0('CLDN', 1:27))
cldn_genes <- c(cldn_genes, 'OCLN')
cldn_genes <- cldn_genes[which(cldn_genes %in% rownames(vsd))]

plot_multiple_genes_mean(vsd, cldn_genes)

get_gene_results(res_m_h, gene_list = cldn_genes)

plotCounts(dds, gene = 'ENSG00000163347.5', intgroup = 'group', returnData = TRUE) %>% 
  ggplot(aes(x = group, y = count))+
  geom_point() + 
  ggtitle('FUT7') +
  theme_classic()

# - - - - - - - - - - 
#### Interferons ####
# - - - - - - - - - - 

gene_id_symbol[grep('Ifna', gene_id_symbol$GENE_SYMBOL, ignore.case = TRUE),]

ifn_genes <- gene_id_symbol[gene_id_symbol$GENE_SYMBOL %in% c(paste0('IFNA', 1:17)), 'GENEID']

#None captured
ifn_genes <- ifn_genes[which(ifn_genes %in% rownames(vsd))]


# - - - - - - - 
#### ISGs ####
# - - - - - - - 

#ISGs from top results in chp_analysis.R script
#where single cell chp cells compared in ChLGTV infection vs PBS
isgs <- toupper(c('Ifit3', 'Gbp3', 'Oasl2', 'Ifi44', 'Irf7', 'Gbp7',
                   'Ifit1', 'Iigp1', 'Rsad2', 'Ifih1', 'Stat1', 'Isg15'))

isg_genes <- isgs[which(isgs %in% rownames(vsd))]

plot_multiple_genes(vsd, isg_genes)
plot_multiple_genes_mean(vsd, isg_genes)


# - - - - - - - - - - - - - - - - - - 
#### Genes from pathway analysis ####
# - - - - - - - - - - - - - - - - - - 

plot_multiple_genes(vsd, gene_list = c('SERPINE1', 'SPP1'))
plotcounts_box(dds, 'SERPINE1')

res_m_h['SERPINE1',]

plotcounts_box(dds, 'FUT7')


# - - - - - - - - - - - - - - 
#### Genes from papers ####
# - - - - - - - - - - - - - - 

#Flavivirus ns1 paper https://www.cell.com/cell-reports/fulltext/S2211-1247(19)30054-3
plot_multiple_genes(vsd, gene_list = c('CTSL', 'HPSE', 'NEU1', 'NEU3', 'NEU4'))

