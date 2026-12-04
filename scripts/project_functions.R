
# - - - - - - - - - - - - - - - - - - - - - - - - - - - 
#Functions to go along with analysis of chp organoid
# - - - - - - - - - - - - - - - - - - - - - - - - - - - 

#Heatmap of mutliple genes from vsd data
plot_multiple_genes <- function(vsd_dat, gene_list){
  
  #Get dat to plot
  plot_dat <-  assay(vsd_dat)[gene_list,]
  
  #Get midpoint of expression for plot
  mid_point = mean(plot_dat)
  
  #Make plot
  assay(vsd_dat)[gene_list,] %>% 
    t() %>% 
    as.data.frame() %>% 
    rownames_to_column(var = 'sample') %>% 
    tidyr::pivot_longer(!sample, names_to = 'gene', values_to = 'exp') %>% 
    ggplot(aes(x = sample, y = gene, fill = exp)) + 
    geom_tile() +
    theme_classic()+
    theme(axis.text.x = element_text(angle = 90)) + 
    scale_fill_gradient2(low = 'white', mid = '#EDAB77', high = '#E83A2A', midpoint = mid_point) +
    ylab('') +
    xlab('')
}

#Heatmap of mutliple genes from vsd data
plot_multiple_genes_mean <- function(vsd_dat, gene_list){
  
  #Get dat to plot
  plot_dat <-  assay(vsd_dat)[gene_list,]
  
  #Get midpoint of expression for plot
  mid_point = mean(plot_dat)
  
  #Format data further for plotting with gene symbols
  plot_dat_formatted <- assay(vsd_dat)[gene_list,] %>% 
    t() %>% 
    as.data.frame() %>% 
    rownames_to_column(var = 'sample') %>% 
    tidyr::pivot_longer(!sample, names_to = 'gene', values_to = 'exp') 
    
  #Create column for treatment group
  plot_dat_formatted$group <- gsub('[0-9]+', '', plot_dat_formatted$sample)
  
  #Average expression levels across group
  plot_data_summarized <- plot_dat_formatted %>% 
    dplyr::group_by(group, gene) %>% 
    dplyr::summarise(mean_exp = mean(exp))
  
  #Plot
  ggplot(plot_data_summarized, aes(x = group, y = gene, fill = mean_exp)) + 
    geom_tile() +
    theme_classic()+
    theme(axis.text.x = element_text(angle = 90)) + 
    scale_fill_gradient2(low = 'white', mid = '#EDAB77', high = '#E83A2A', midpoint = mid_point) +
    ylab('') +
    xlab('')
}


#Box plot of single gene from deseq2 object. Split by treatment group
plotcounts_box <- function(dds_dat, gene_feature){
  plotCounts(dds_dat, gene =gene_feature, intgroup = 'group', returnData = TRUE) %>% 
    ggplot(aes(x = group, y = count)) +
    geom_boxplot()+
    geom_point()+
    theme_classic()+
    ggtitle(gene_feature)
}


