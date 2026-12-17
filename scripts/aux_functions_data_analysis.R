# For data wrangling
pacman::p_load(chemometrics, compositions)

# For overall operations
pacman::p_load(tidyverse)

# For image manipulations
pacman::p_load(officer, rvg, cowplot)
conflicts_prefer(tidyr::expand)
# For metagenomics
pacman::p_load(vegan, metagenomeSeq)
# Since segments is found in both graphics and compositions

conflicts_prefer(graphics::segments)
conflicted::conflicts_prefer(stats::dist)

# color.list <- c("#E64B35FF", "#4DBBD5FF", "#00A087FF", "#3C5488FF", "#F39B7FFF", 
#                 "#8491B4FF", 
#                 "#91D1C2FF", "#B09C85FF", "#FAFD7CFF", "#82491EFF", "#B7E4F9FF",
#                 "#FB6467FF",
#                 "#526E2DFF", "#E762D7FF", "#FAE48BFF", "#A6EEE6FF", "#95CC5EFF",
#                 "#CDB4E0" , "#A4E9E4" , "#98B63C" , "#53B2E0")
# 
# 
color.list.more <- c("#E5E775" , "#D74B86" , "#E5C77A" , "#EAE9B8" , "#64A28D" ,
                     "#A3E871" , "#E38D65",
                "#A4A165" , "#E48DC6" , "#AFF0C9" , "#C2E699" , "#58E478" , "#CFEA3D" , "#EAAB30",
                "#6D6A9A" , "#843FE8" , "#E25249" , "#916F76" , "#5BECDB" , "#A4C49B" , "#E54AE1",
                "#4DBF93" , "#B0CDE7" , "#7AA6E6" , "#67C8D9" , "#96A5A8" , "#D971D7" , "#647CDA",
                "#E5C2A6" , "#8C5DDF" , "#DD9AA5" , "#84EBA3" , "#DEEBDF" , "#BD94E7" , "#E5D4E2",
                "#76EA3C" , "#CDB4E0" , "#A4E9E4" , "#98B63C" , "#53B2E0")
color.list.more %<>% sort()
length(color.list.more)
#site_colours <- c('Axilla' = '#006400',
                  # 'Cheek' = '#8b0000',
                  # 'Scalp' = '#00008B',
                  # 'Antecubital Fossa' = '#ccbb44')

#sampletypecol <- c('Chinese' ='#8b0000',
#'Caucasian' =  '#00008B')


#pcoa.colors <- c("#E64B35FF", "#4DBBD5FF", "#3C5488FF")
## ggplot2 preset theme
#color.list.bigger <- c("#7b3bd5","#b0e339","#38208f","#62d955","#d146d1","#d8d441","#5061de","#e6b736","#7a2f95","#b9e076","#a26ddc","#75a237","#e44197","#62e0a1","#e83c6a","#3e833b","#a53e91","#bedca1","#371858","#e0c979","#464b9b","#df872f","#5e8be3","#e24720","#68d9dc","#db4241","#59ad87","#a52664","#b5deca","#8c2d1a","#66adda","#bf6435","#456ca2","#a48931","#dd82d5","#616427","#987dc1","#2d3a1b","#e682ac","#3d664e","#b53a52","#5f9896","#7e2831","#b4cae0","#4d231a","#d0b0e3","#22252b","#e0c9b7","#26274b","#dd9e79","#45192f","#959a70","#732753","#316777","#e27474","#4f4a5c","#865728","#674475","#d59ba1","#6e7693","#b6547e","#76614e","#aa97aa","#9b5d55","#95627a")
color.list.bigger <- c("#213900", "#8e35e5", "#00c53e", "#1c02b0", "#f8e500", "#6c5cff", "#96ca00", "#0159eb", "#00f685", "#ff58ee", "#009118", "#ce63ff", "#c3ff8c", "#0138ba", "#f3ab00", "#001d7a", "#a4ffb9", "#b400aa", "#628500", "#ff44c1", "#008950", "#9f0089", "#27fbff", "#f13400", "#009eed", "#ff5132", "#0263c6", "#dd7900", "#7c82ff", "#978900", "#53007a", "#ffe58b", "#160035", "#99ffe2", "#d20031", "#02be9d", "#be0064", "#4d6f00", "#ff88f3", "#415500", "#c99eff", "#ae5c00", "#6ad3ff", "#af0015", "#01a7c6", "#ff6960", "#007669", "#ff6aa4", "#004226", "#ff81d2", "#403400", "#edb2ff", "#684600", "#dfcaff", "#000d16", "#dfffd7", "#350041", "#ffb777", "#001e52", "#ff955f", "#00598c", "#ffb98e", "#0f001d", "#ffe7ef", "#3c0000", "#bee0ff", "#89001c", "#00728e", "#8c0042", "#006164", "#ff8bbe", "#251800", "#ffbad6", "#380023", "#ffc4b2", "#004060", "#ffa4c3", "#004755", "#65002f", "#5c2b00")
#colouspala <- c("#E5F5F9", "#1D91C0", "#67001F", "#F7FCFD", "#CB181D", "#78C679", "#F46D43", "#A6CEE3", "#FD8D3C", "#A6D854","#D4B9DA", "#6A51A3", "#7F0000", "#D9D9D9", "#FFF7BC", "#000000", "#F0F0F0", "#C7EAE5", "#003C30", "#F16913","#FFF7FB", "#8C6BB1", "#C7E9B4","#762A83", "#FC9272", "#AE017E", "#F7F7F7", "#DF65B0", "#EF3B2C", "#74C476")

TSSnorm = function(features) {
  # Convert to Matrix from Data Frame
  features_norm = as.matrix(features)
  dd <- colnames(features_norm)
  # TSS Normalizing the Data
  features_TSS <- vegan::decostand(
    features_norm,
    method = "total",
    MARGIN = 1,
    na.rm = TRUE)
  #Note - rows - samples, columns - organisms
  # Convert back to data frame
  features_TSS <- as.data.frame(features_TSS)
  # Rename the True Positive Features - Same Format as Before
  colnames(features_TSS) <- dd
  # Return
  return(features_TSS)
}

CSSnorm = function(features, logcase) {
  # Convert to Matrix from Data Frame
  #features_norm = as.matrix(features)
  #dd <- colnames(features_norm)
  # Retaining the same function from what was used earlier
  
  features_CSS <- data.frame(metagenomeSeq::MRcounts(cumNorm(newMRexperiment(features),p=0.5), 
            norm = TRUE, log=logcase))
  # CSS Normalizing the Data
  # Create the metagenomeSeq object
  # MGS = metagenomeSeq::newMRexperiment(
  #   t(features_norm),
  #   featureData = NULL,
  #   libSize = NULL,
  #   normFactors = NULL
  # )
  # # Trigger metagenomeSeq to calculate its Cumulative Sum scaling factor.
  # MGS = metagenomeSeq::cumNorm(MGS, p =metagenomeSeq::cumNormStat(MGS))
  # # Save the normalized data as data.frame
  # features_CSS = as.data.frame(t(
  #   metagenomeSeq::MRcounts(MGS, norm = TRUE, log = logcase)))
  # 
  # # Rename the True Positive Features - Same Format as Before
  # colnames(features_CSS) <- dd
  
  
  # Return as list
  return(features_CSS)
}

ILRnorm <- function(features){
  features_norm = as.matrix(features)
  dd <- colnames(features_norm)
  print(length(dd))
  # ILR Normalizing the Data
  features_ILR <- compositions::ilr(features_norm)
  # Convert back to data frame
  features_ILR <- as.data.frame(features_ILR)
  # Rename the True Positive Features - Same Format as Before
  #colnames(features_ILR) <- dd
  # Return
  return(features_ILR)
}


ALRnorm = function(features, refcolname) {
  # Convert to Matrix from Data Frame
  colnumber = which(colnames(features) == refcolname)
  features_norm = as.matrix(features)
  dd <- colnames(features_norm)
  # CLR Normalizing the Data
  if (any(features_norm==0)){
    features_ALR <- chemometrics::alr(features_norm + 1, colnumber)
  }
  else{
    features_ALR <- chemometrics::alr(features_norm, colnumber)
  }
  # Convert back to data frame
  features_ALR <- as.data.frame(features_ALR)
  # Rename the True Positive Features - Same Format as Before
  #colnames(features_ALR) <- dd
  # Return
  return(features_ALR)
}

# Alpha diversity

getalphadiv <- function(taxa_both, metadata_both){
  #browser()
  shannon_index <-
    data.frame(diversity(t(taxa_both), index = "shannon"))
  colnames(shannon_index)[1] <- "shannon"
  shannon_index <- shannon_index %>% rownames_to_column('library_id')
  simpson_index <-
    data.frame(diversity(t(taxa_both), index = "simpson"))
  colnames(simpson_index)[1] <- "simpson"
  simpson_index <- simpson_index %>% rownames_to_column('library_id')
  
  richness <- specnumber(t(taxa_both))
  evenness <- shannon_index$shannon/log(richness) 
  evenness <- evenness %>% data.frame() %>% rownames_to_column('library_id')
  colnames(evenness)[2] <- "evenness"
  #browser()
  all_diversities <- merge(shannon_index, simpson_index)
  all_diversities <- merge(all_diversities, evenness)
  
  all_alpha <- richness %>%
    enframe("name" = "library_id", "value" = "richness") %>% merge(all_diversities) %>%
    left_join(metadata_both)
  medianval <- all_alpha %>%
    select(c("library_id", "richness","shannon",
             "simpson", "evenness", "sample_id", "timepoints",
             "age_g", "side", "label_reorder")) %>%
    melt() %>% filter(label_reorder != "NA") %>% 
    group_by(label_reorder, variable, side, age_g) %>% 
    summarise(med=median(value))
  
  #medianval %<>%   select(timepoints, side, age_g, medianvalue, variable, label_reorder) %>% unique() %>% drop_na()
  
  
  alpha_plot <-  
    all_alpha %>%   
    select(c("library_id", "richness","shannon",
                                          "simpson", "evenness", "sample_id", "timepoints",
                                          "age_g", "side", "label_reorder")) %>% 
    melt() %>% 
    filter(label_reorder != "NA") %>% 
    ggplot(., aes(x=label_reorder , y=value, fill=side))+
    ggh4x::facet_grid2(age_g~variable, scales='free', independent = "all") +
    geom_boxplot() + scale_fill_manual(values=sampletypecol) +
    labs(fill="Sample Type") +
    theme(legend.position = 'bottom',
          strip.text.x = element_text(size = 12),
          legend.title = element_text(size=12),
          legend.text = element_text(size=12)) +
    ylab('Value') +
    xlab('') +
    geom_text(data=medianval, aes( y=med, label=round(med,2), color=side),
              position = position_dodge(width = 0.8),
              size = 4,
              vjust = -0.45,
              color = "black", fontface = 'bold'
    ) +
    scale_y_continuous(breaks = scales::pretty_breaks(n=6))
  alphamet <- list("all_alpha"=all_alpha, "alpha_plot"=alpha_plot, "median_val"=medianval)
  return(alphamet)}
findunclass <- function(taxa_both_withunclass){
  length(which(grepl('unclassified', rownames(taxa_both_withunclass))))} #113}

getalphadivsitewithclass <- function(metadata_both,
                                   taxa_both_withunclass,
                                   taxa_both, site)
{
  site_metadata <- metadata_both %>% 
    filter(Site == site)
  site_taxa_withunclass <- taxa_both_withunclass %>% 
    select(site_metadata$LibraryID)
  findunclass(site_taxa_withunclass)
  site_taxa <- taxa_both  %>%
    select(site_metadata$LibraryID)
  site_nonzeros <- site_taxa_withunclass[rowSums(site_taxa_withunclass) > 0,] %>% 
    rownames_to_column('Orgs')
  site_nonzeros %>% 
    filter(grepl('unclassified', Orgs)) %>%
    pull('Orgs')
  site_withunclass <- getalphadiv(site_taxa_withunclass, site_metadata)
  site_woclass <- getalphadiv(site_taxa, site_metadata)
  site_alpha_metric <- rbind(
    site_withunclass$all_alpha %>% mutate('type'='withunclass'),
    site_woclass$all_alpha %>% mutate('type'='wounclass'))
 return(site_alpha_metric)
}
library(ggforce)
splitFacet <- function(x){
  facet_vars <- names(x$facet$params$facets)         # 1
  x$facet    <- ggplot2::ggplot()$facet              # 2
  datasets   <- split(x$data, x$data[facet_vars])    # 3
  new_plots  <- lapply(datasets,function(new_data) { # 4
    x$data <- new_data
    x})
}  
perform_pcoa <- function(taxa, metadata, labelneeded=FALSE){
  #browser()
  # Distance metric bray curtishttp://127.0.0.1:27921/graphics/plot_zoom_png?width=1745&height=925
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  
  dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
    left_join(metadata)
  #browser()  
  dat_merged_all <- dat_merged_all %>% filter(age_g != 'Blank')
  # geom_density_2d(aes(x = V1, y = V2),
  #                 inherit.aes = FALSE,
  #                 col = 'grey',
  #                 lwd = 0.5) +
  if (labelneeded == TRUE){
  pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, label=subject_id))+ 
    facet_wrap(~age_g, scales = 'free') +
   
    labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
         y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
    geom_point(
      data = subset(dat_merged_all,
                    timepoints == "T0-Pre"),
      aes(color=timepoints),
      
      size = 4,
    ) +
    geom_point(
      data = subset(dat_merged_all,
                    timepoints == "T0-Post"),
      aes(color=timepoints),
      size = 4,
    ) +
    
    geom_point(
      data = subset(dat_merged_all,
                    timepoints == "T1"),
      aes(color=timepoints),
      size = 4,
    )+
    geom_point(
      data = subset(dat_merged_all,
                    timepoints == "T2"),
      aes(color=timepoints),
      size = 4,
    ) +
    geom_point(
      data = subset(dat_merged_all,
                    timepoints == "T3"),
      aes(color=timepoints),
      size = 4,
    ) +
    geom_point(
      data = subset(dat_merged_all,
                    timepoints == "T4"),
      aes(color=timepoints),
      size = 4,
    ) + ggrepel::geom_text_repel(data = subset(dat_merged_all, age_g=='Old'),
                                   hjust=0.2, vjust=0.2, size=5, max.overlaps = 30)+
    theme_bw() +
    scale_color_manual(
      values = c(
        "T0-Pre" = "#7FC97F",
        "T0-Post" = "#BEAED4",
        'T1' =  "#F0027F",
        'T2' = "#FFFF99",
        'T3' = "#386CB0",
        'T4'= "#BF5B17"
      )) + 
    theme(
      
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 12),
      legend.position="bottom",
      legend.title = element_text(size=14, face="bold"),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(), 
      axis.title       = element_text(face="bold", size=12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
      strip.text = element_text(size=14),
      plot.title = element_text(hjust = 0.5)
    )   + labs(shape="Position", colour="Site") + 
    ggtitle("PCoA based on Bray Curtis distance")
  
  print(pcoa)}
  else{
    pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, label=subject_id))+ 
      facet_wrap(~age_g, scales = 'free') +
      
      labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
           y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Pre"),
        aes(color=timepoints),
        
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Post"),
        aes(color=timepoints),
        size = 4,
      ) +
      
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T1"),
        aes(color=timepoints),
        size = 4,
      )+
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T2"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T3"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T4"),
        aes(color=timepoints),
        size = 4,
      ) +
      theme_bw() +
      scale_color_manual(
        values = c(
          "T0-Pre" = "#7FC97F",
          "T0-Post" = "#BEAED4",
          'T1' =  "#F0027F",
          'T2' = "#FFFF99",
          'T3' = "#386CB0",
          'T4'= "#BF5B17"
        )) + 
      theme(
        
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 12),
        legend.position="bottom",
        legend.title = element_text(size=14, face="bold"),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.title       = element_text(face="bold", size=12),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        strip.text = element_text(size=14),
        plot.title = element_text(hjust = 0.5)
      )   + labs(shape="Position", colour="Site") + 
      ggtitle("PCoA based on Bray Curtis distance")
    
    print(pcoa)
    
  }
return(pcoa)  
  #ggrepel::geom_text_repel(hjust=0.2, vjust=0.2, size=5, max.overlaps = 30) +
}
perform_pcoa_oldyoung_withlabels <- function(taxa, metadata, labelneeded=FALSE, agegroup){
  #browser()
  # Distance metric bray curtishttp://127.0.0.1:27921/graphics/plot_zoom_png?width=1745&height=925
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  
  dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
    left_join(metadata)
  #browser()  
  dat_merged_all <- dat_merged_all %>% filter(age_g != 'Blank')
  # geom_density_2d(aes(x = V1, y = V2),
  #                 inherit.aes = FALSE,
  #                 col = 'grey',
  #                 lwd = 0.5) +
  dat_merged_all <- dat_merged_all %>% filter(age_g==agegroup) 
  
  
    pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, label=subject_id))+ 
      facet_wrap(~age_g, scales = 'free') +
      
      labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
           y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Pre"),
        aes(color=timepoints),
        
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Post"),
        aes(color=timepoints),
        size = 4,
      ) +
      
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T1"),
        aes(color=timepoints),
        size = 4,
      )+
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T2"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T3"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T4"),
        aes(color=timepoints),
        size = 4,
      ) + 
      ggrepel::geom_text_repel(data = 
                                 subset(dat_merged_all, age_g=='Old'),
                                hjust=0.2, vjust=0.2, size=6,
                               max.overlaps = 15)+
      theme_bw() +
      scale_color_manual(
        values = c(
          "T0-Pre" = "#7FC97F",
          "T0-Post" = "#BEAED4",
          'T1' =  "#F0027F",
          'T2' = "#FFFF99",
          'T3' = "#386CB0",
          'T4'= "#BF5B17"
        )) + 
      theme(
        
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 12),
        legend.position="bottom",
        legend.title = element_text(size=14, face="bold"),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.title       = element_text(face="bold", size=18),
        axis.text.x = element_text(size=16),
        axis.text.y = element_text(size=16),
        strip.text = element_text(size=14),
        plot.title = element_text(hjust = 0.5, size=20)
      )   + labs(shape="Position", colour="Site") + 
      ggtitle("PCoA based on Bray Curtis distance")
    
    print(pcoa)}
  


perform_pcoa_oldyoung <- function(taxa, metadata, labelneeded=FALSE, agegroup){
  #browser()
  # Distance metric bray curtishttp://127.0.0.1:27921/graphics/plot_zoom_png?width=1745&height=925
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  
  dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
    left_join(metadata)
  #browser()  
  dat_merged_all <- dat_merged_all %>% filter(age_g != 'Blank')
  # geom_density_2d(aes(x = V1, y = V2),
  #                 inherit.aes = FALSE,
  #                 col = 'grey',
  #                 lwd = 0.5) +
  dat_merged_all <- dat_merged_all %>% filter(age_g==agegroup) 
  
  if (labelneeded == TRUE){
    pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, label=subject_id))+ 
      facet_wrap(~age_g, scales = 'free') +
      
      labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
           y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Pre"),
        aes(color=timepoints),
        
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Post"),
        aes(color=timepoints),
        size = 4,
      ) +
      
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T1"),
        aes(color=timepoints),
        size = 4,
      )+
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T2"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T3"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T4"),
        aes(color=timepoints),
        size = 4,
      ) + ggrepel::geom_text_repel(data = subset(dat_merged_all, age_g=='Old'),
                                   hjust=0.2, vjust=0.2, size=5, max.overlaps = 30)+
      theme_bw() +
      scale_color_manual(
        values = c(
          "T0-Pre" = "#7FC97F",
          "T0-Post" = "#BEAED4",
          'T1' =  "#F0027F",
          'T2' = "#FFFF99",
          'T3' = "#386CB0",
          'T4'= "#BF5B17"
        )) + 
      theme(
        
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 12),
        legend.position="bottom",
        legend.title = element_text(size=14, face="bold"),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.title       = element_text(face="bold", size=12),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        strip.text = element_text(size=14),
        plot.title = element_text(hjust = 0.5)
      )   + labs(shape="Position", colour="Site") + 
      ggtitle("PCoA based on Bray Curtis distance")
    
    print(pcoa)}
  else{
    pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, label=subject_id))+ 
      facet_wrap(~age_g, scales = 'free') +
      
      labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
           y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Pre"),
        aes(color=timepoints),
        
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Post"),
        aes(color=timepoints),
        size = 4,
      ) +
      
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T1"),
        aes(color=timepoints),
        size = 4,
      )+
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T2"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T3"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T4"),
        aes(color=timepoints),
        size = 4,
      ) +
      theme_bw() +
      scale_color_manual(
        values = c(
          "T0-Pre" = "#7FC97F",
          "T0-Post" = "#BEAED4",
          'T1' =  "#F0027F",
          'T2' = "#FFFF99",
          'T3' = "#386CB0",
          'T4'= "#BF5B17"
        )) + 
      theme(
        
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 12),
        legend.position="bottom",
        legend.title = element_text(size=14, face="bold"),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.title       = element_text(face="bold", size=12),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        strip.text = element_text(size=14),
        plot.title = element_text(hjust = 0.5)
      )   + labs(shape="Position", colour="Site") + 
      ggtitle("PCoA based on Bray Curtis distance")
    
    print(pcoa)
    
  }
  return(pcoa)  
  #ggrepel::geom_text_repel(hjust=0.2, vjust=0.2, size=5, max.overlaps = 30) +
}

perform_pcoa_all <- function(taxa, metadata, labelneeded=FALSE, agegroup){
  
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  #browser()
  dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
    left_join(metadata) %>% filter(age_g !='Blank')
  
  pcoa_all <- ggplot(dat_merged_all, aes(x=V1, y=V2, colour=age_g))+ 
    facet_wrap(~side, scales = 'free') +
    
    labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
         y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) +
    geom_point(size=3) +
    scale_colour_manual(values=c('red', 'blue'))
  
  return(pcoa_all)
  
}


perform_pcoa_all_timepoints <- function(taxa, metadata, labelneeded=FALSE, agegroup){
  
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  browser()
  dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
    left_join(metadata) %>% filter(age_g !='Blank')
  
  pcoa_all <- ggplot(dat_merged_all, aes(x=V1, y=V2, colour=age_g))+ 
    facet_wrap(~side, scales = 'free') +
    
    labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
         y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) +
    geom_point(size=3) +
    scale_colour_manual(values=c('red', 'blue'))
  
  return(pcoa_all)
  
}
finddist <- function(tax_profiles, metadata_order)
{
  Dist_mat <- vegdist(t(tax_profiles), 
                      method = 'bray', 
                      upper = TRUE)
  df_D <- melt(as.matrix(Dist_mat),
               varnames = c("row", "col")) %>% 
    distinct(row, col, .keep_all = TRUE)
  
  #df[as.numeric(df_D$row) > as.numeric(df_D$col), ]
  df_D <- unique(t(apply(df_D, 1, sort))) %>% data.frame()
  #browser()
  df_D <- subset(df_D, df_D$X2 != df_D$X3) %>%
    rename('library_id'='X2', 'library_id_2'='X3')
  df_D <- left_join(df_D, metadata_order, by='library_id')
  #browser()
  df_D %<>% 
    dplyr::select('X1','library_id',  'library_id_2', 'subject_id', 'side',
                  'timepoints', 'age_g') %>% 
    rename('library_id_1'='library_id', 'library_id'='library_id_2')
  df_D <- left_join(df_D, metadata_order, by='library_id') %>%
     dplyr::select('X1','library_id_1',  'library_id','subject_id.x',
                   'subject_id.y', 'age_g.x', 'age_g.y', 'side.x', 'side.y', 
                   'timepoints.x', 'timepoints.y')
  #toplot <- subset(df_D, df_D$AgeG.x ==df_D$AgeG.y)
  return(df_D)
}

perform_pcoa_onlydensity <- function(taxa, metadata){
  #browser()
  # Distance metric bray curtis
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  
  dat_merged_all <- cmdvals %>% rownames_to_column('LibraryID') %>% 
    left_join(metadata)
  
  dat_merged_all <- dat_merged_all %>% filter(Site != 'Blank')
  pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2))+
    geom_density_2d(aes(x = V1, y = V2, colour=Site),
                    lwd = 0.5) +
    labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
         y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
    theme_bw() +
    scale_color_manual(
      values = c(
        'Axilla' = '#006400',
        'Cheek' = '#8b0000',
        'Scalp' = '#00008B',
        'Antecubital Fossa' = '#ccbb44'
      )) +
    theme(
      
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 12),
      legend.position="bottom",
      legend.title = element_text(size=14, face="bold"),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(), 
      axis.title       = element_text(face="bold", size=12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
      plot.title = element_text(hjust = 0.5)
    )   + labs(shape="Position", colour="Site") + 
    ggtitle("PCoA based on Bray Curtis distance")
  
  print(pcoa)
  
 }


perform_pcoa_densitycurves <- function(taxa, metadata){
  #browser()
  # Distance metric bray curtis
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  
  dat_merged_all <- cmdvals %>% rownames_to_column('LibraryID') %>% 
    left_join(metadata)
  
  dat_merged_all <- dat_merged_all %>% filter(Site != 'Blank')
  pcoa <- ggplot(cmdvals, aes(x=V1, y=V2))+
    geom_density_2d(aes(x = V1, y = V2),
                    inherit.aes = FALSE,
                    col = 'grey',
                    lwd = 0.5) +
    labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
         y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
    theme_bw() +
    scale_color_manual(
      values = c(
        'Axilla' = '#006400',
        'Cheek' = '#8b0000',
        'Scalp' = '#00008B',
        'Antecubital Fossa' = '#ccbb44'
      )) +
    geom_point(
      data = subset(dat_merged_all,
                    Site == 'Axilla'),
      aes( color = Site),
      size = 4,
    ) +
    geom_point(
      data = subset(dat_merged_all,
                    Site == 'Scalp'),
      aes( color = Site),
      size = 4,
    ) +
    geom_point(
      data = subset(dat_merged_all,
                    Site == 'Cheek'),
      aes(color = Site),
      size = 4,
    ) +
    geom_point(
      data = subset(dat_merged_all,
                    Site == 'Antecubital Fossa'),
      aes(color = Site),
      size = 4,
    ) +
    theme(
      
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 12),
      legend.position="bottom",
      legend.title = element_text(size=14, face="bold"),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(), 
      axis.title       = element_text(face="bold", size=12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
      plot.title = element_text(hjust = 0.5)
    )   + labs(shape="Position", colour="Site") + 
    ggtitle("PCoA based on Bray Curtis distance")
  
   xdens <- 
    axis_canvas(pcoa, axis = "x") + 
    geom_density(data = dat_merged_all, 
                 aes(x = V1, fill = Site)) +
     scale_fill_manual(
       values = c(
         'Axilla' = '#006400',
         'Cheek' = '#8b0000',
         'Scalp' = '#00008B',
         'Antecubital Fossa' = '#ccbb44'
       )) 
  ydens <-
    axis_canvas(pcoa, axis = "y", coord_flip = TRUE) + 
    geom_density(data = dat_merged_all,
                 aes(x = V2, fill = Site)) +
    scale_fill_manual(
      values = c(
        'Axilla' = '#006400',
        'Cheek' = '#8b0000',
        'Scalp' = '#00008B',
        'Antecubital Fossa' = '#ccbb44'
      )) +
    coord_flip()
  pcoa <- pcoa %>%
    insert_xaxis_grob(xdens, grid::unit(1, "in"), position = "top") %>%
    insert_yaxis_grob(ydens, grid::unit(1, "in"), position = "right") %>%
    ggdraw() +
    scale_fill_manual(
      values = c(
        'Axilla' = '#006400',
        'Cheek' = '#8b0000',
        'Scalp' = '#00008B',
        'Antecubital Fossa' = '#ccbb44'
      )) 
  return(pcoa)
}

perform_pcoa_ethnicgroups <- 
  function(taxa, metadata, title){
    #browser()
    # Distance metric bray curtis
    distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
    cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
    eigen <- cmds$eig / sum(cmds$eig) * 100
    cmdvals <- as.data.frame(cmds$points)
    
    dat_merged_all <- cmdvals %>% rownames_to_column('LibraryID') %>% 
      left_join(metadata)
    
    dat_merged_all <- dat_merged_all %>% filter(Site != 'Blank')
    pcoa <- ggplot(cmdvals, aes(x=V1, y=V2))+
      geom_density_2d(aes(x = V1, y = V2),
                      inherit.aes = FALSE,
                      col = 'grey',
                      lwd = 0.5) +
      labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
           y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
      theme_bw() +
      scale_color_manual(
        values = c(
          'Axilla' = '#006400',
          'Cheek' = '#8b0000',
          'Scalp' = '#00008B',
          'Antecubital Fossa' = '#ccbb44'
        ))+
      geom_point(
        data = subset(dat_merged_all,
                      Site == 'Axilla'),
        aes(color = Site,shape=sampletype),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      Site == 'Scalp'),
        aes(color = Site,shape=sampletype),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      Site == 'Cheek'),
        aes(color = Site,shape=sampletype),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      Site == 'Antecubital Fossa'),
        aes(color = Site,shape=sampletype),
        size = 4,
      ) + scale_shape_manual(values=c(16,3))+
      theme(
        legend.box="vertical", 
        legend.margin=margin(),
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 12),
        legend.position="bottom",
        legend.title = element_text(size=14, face="bold"),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.title       = element_text(face="bold", size=12),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        plot.title = element_text(hjust = 0.5)
      )   + labs(shape="Ethnicity", colour="Site") + 
      ggtitle(title)
    
    xdens <- 
      axis_canvas(pcoa, axis = "x") + 
      geom_density(data = dat_merged_all, 
                   aes(x = V1, fill = Site)) +
      scale_fill_manual(
        values = c(
          'Axilla' = '#006400',
          'Cheek' = '#8b0000',
          'Scalp' = '#00008B',
          'Antecubital Fossa' = '#ccbb44'
        )) 
    ydens <-
      axis_canvas(pcoa, axis = "y", coord_flip = TRUE) + 
      geom_density(data = dat_merged_all,
                   aes(x = V2, fill = Site)) +
      scale_fill_manual(
        values = c(
          'Axilla' = '#006400',
          'Cheek' = '#8b0000',
          'Scalp' = '#00008B',
          'Antecubital Fossa' = '#ccbb44'
        )) +
      coord_flip()
    pcoa <- pcoa %>%
      insert_xaxis_grob(xdens, grid::unit(1, "in"), position = "top") %>%
      insert_yaxis_grob(ydens, grid::unit(1, "in"), position = "right") %>%
      ggdraw() +
      scale_fill_manual(
        values = c(
          'Axilla' = '#006400',
          'Cheek' = '#8b0000',
          'Scalp' = '#00008B',
          'Antecubital Fossa' = '#ccbb44'
        )) 
    return(pcoa)
  }
  
do_clustering_on_pcoa <- function(taxa, metadata)
{
  
    distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
    cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
    eigen <- cmds$eig / sum(cmds$eig) * 100
    cmdvals <- as.data.frame(cmds$points)
    #browser()
    dat_merged_all <- cmdvals %>% rownames_to_column('LibraryID') %>% 
      left_join(metadata)
    dat_merged_all <- dat_merged_all %>% filter(Site != 'Blank')
    
}
  
  

perform_pcoa_twogroups_site <- function(taxa, metadata, site){
  #browser()
  # Distance metric bray curtis
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  #browser()
  dat_merged_all <- cmdvals %>% rownames_to_column('LibraryID') %>% 
    left_join(metadata)
  dat_merged_all <- dat_merged_all %>% filter(Site != 'Blank')
  pcoa <- ggplot(dat_merged_all, aes(x = V1, y = V2, colour = sampletype)) +
    geom_density_2d(
      aes(x = V1, y = V2),
      inherit.aes = FALSE,
      col = 'grey',
      lwd = 0.5
    ) + 
    labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
         y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) +
    geom_point(
      data = subset(dat_merged_all,
                    sampletype == 'Chinese'),
      aes(color = sampletype),
      size = 2,
    ) +
    geom_point(
      data = subset(dat_merged_all,
                    sampletype == 'Caucasian'),
      aes(color = sampletype),
      size = 2,
    ) +
    theme_bw() +
    scale_color_manual(values = c(
      'Chinese' = '#8b0000',
      'Caucasian' = '#00008B'
    )) +
    theme(
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 11),
      legend.position = "bottom",
      legend.title = element_text(size = 10, face = "bold"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title       = element_text(face = "bold", size = 11),
      axis.text.x = element_text(size = 11),
      axis.text.y = element_text(size = 11),
      plot.title = element_text(size=11, hjust = 0.5)
    )   + labs(colour = "Sample Type") +
    ggtitle(paste0(site)) 
  
  print(pcoa)
  v1_violin_plot <-  ggplot(dat_merged_all, aes(x=sampletype, y=V1, fill=sampletype)) + geom_boxplot()+
      facet_wrap(~Site, nrow = 1) + theme_bw()  +scale_fill_manual(values=sampletypecol)+
      theme(
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 11),
        legend.position = "none",
        legend.title = element_text(size = 10, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title       = element_text(face = "bold", size = 11),
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(size=11, hjust = 0.5),
        strip.text = element_text(face = "bold", size = 13)
      ) + xlab('') +
    stat_compare_means(method="wilcox.test",
                       label = "p.signif")
    v2_violin_plot <- ggplot(dat_merged_all, aes(x=sampletype, y=V2, fill=sampletype)) + geom_boxplot()+
      facet_wrap(~Site, nrow=1) + theme_bw()  +scale_fill_manual(values=sampletypecol)+
      theme(
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 11),
        legend.position = "none",
        legend.title = element_text(size = 10, face = "bold"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title       = element_text(face = "bold", size = 11),
        axis.text.x = element_text(size = 11),
        axis.text.y = element_text(size = 11),
        plot.title = element_text(size=11, hjust = 0.5),
        strip.text = element_text(face = "bold", size = 13)
      ) + xlab('') +
      stat_compare_means(method="wilcox.test",
                         label = "p.signif")
    comb_viol_plot <- cowplot::plot_grid(v1_violin_plot, v2_violin_plot, nrow = 2)
  print(v1_violin_plot)
  print(v2_violin_plot)
  return(list(pcoa, v1_violin_plot, v2_violin_plot, comb_viol_plot))
}

#n_features <- 15


top_features_mean <- function(taxa_profile, n_features){
  # Across all sites mean
  mean_val <-
    taxa_profile %>% 
    rowMeans() %>% 
    as.data.frame() %>%
    rename('mean'='.') %>%
    rownames_to_column('taxa') %>% 
    arrange(desc(mean))
  taxa_profile_fil <- taxa_profile[mean_val$taxa[1:n_features],]
  taxa_profile_fil <- taxa_profile_fil %>%
    rownames_to_column('taxa') %>% melt %>% 
    mutate(taxa = forcats::fct_reorder(taxa, value, .fun = mean))
  return(taxa_profile_fil)
}

# Per site stacked plot with mean abundances of all organisms
# Less than 2% organism will be put in others

find_orgs_to_plot <- function(taxa_west, metadata_west){
  orgs_to_plot <- taxa_west %>%
    rownames_to_column('taxa') %>% 
    melt(variable.name = 'library_id') %>% 
    left_join(metadata_west,by = 'library_id') %>%
    group_by(age_g, timepoints, side, taxa) %>%
    summarise(meanval = mean(value)) %>% 
    mutate(taxaplot = case_when(meanval < 0.5 ~'Others',
                                TRUE~taxa))  %>% 
    aggregate(meanval~taxaplot+side, sum) %>% 
    mutate(taxaplot = forcats::fct_reorder(taxaplot, meanval, .fun = sum))
  return(orgs_to_plot)}


# Find orgs to plot for blank
find_orgs_to_plot_blank <- function(taxa_west, metadata_west){
  orgs_to_plot <- taxa_west %>%
    rownames_to_column('taxa') %>% 
    melt(variable.name = 'LibraryID') %>% 
    left_join(metadata_west,by = 'LibraryID') %>%
    group_by(Site, taxa) %>%
    summarise(meanval = mean(value)) %>% 
    mutate(taxaplot = case_when(meanval < 0.5 ~'Others',
                                TRUE~taxa))  %>% 
    aggregate(meanval~taxaplot+Site, sum) %>% 
    mutate(taxaplot = forcats::fct_reorder(taxaplot, meanval, .fun = sum)) %>% 
    filter(meanval !=0)
  return(orgs_to_plot)}


# Plot overview
plot_stacked_sides_ageg <- function(orgstoplot)
{
  stack_plot <- ggplot(orgstoplot, aes(x = timepoints, y = meanval, fill = taxaplot)) +
    geom_bar(stat = "identity",
             colour = 'black',
             width = 0.5) +
    facet_grid( age_g ~side, scales = 'free') +
    
    scale_fill_manual(values = color.list.bigger) +
    theme_bw() + labs(x = NULL, y = "Relative Abundances (Mean)") +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title       = element_text(face = "bold", size = 13),
      strip.text       = element_text(face = "bold", size = 13),
      strip.background = element_rect(fill = "grey90"),
      legend.position  = "right",
      legend.spacing = unit(0.35, "cm"),
      legend.key = element_rect(colour = "black"),
      legend.text = element_text(size = 8.5, face = "italic"),
      axis.text.x = element_text(size = 13, color = 'black'),
      axis.text.y = element_text(size = 13, color = 'black'),
      legend.title = element_blank()
    ) 
  return(stack_plot)
  
}

width_scale <- 10
plot_stacked_site_group <- function(orgs_to_plot, 
                                    blank_plot=FALSE,
                                    site_more=TRUE){
  orgs_to_plot <- orgs_to_plot %>%
    mutate(taxaplot = str_replace_all(taxaplot, 's__', '')) %>% 
    mutate(taxaplot = str_replace_all(taxaplot, '_', ' '))
  
  if (blank_plot ==FALSE) {
    orgs_to_plot <- orgs_to_plot %>% filter(Site != 'Blank')
  }
  else{
    orgs_to_plot <- orgs_to_plot
  }
  if (site_more == TRUE) {
    stacked_plot <-
      ggplot(orgs_to_plot, aes(x = Site, y = meanval, fill = taxaplot)) +
      geom_bar(stat = "identity",
               colour = 'black',
               width = 0.5) +
      facet_wrap(. ~ Site, scales = 'free') +
      ylim(0, 100) +
      scale_fill_manual(values = color.list.more) +
      theme_bw() + labs(x = NULL, y = "Relative Abundances (Mean)") +
        theme(
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          axis.title       = element_text(face = "bold", size = 13),
          strip.text       = element_text(face = "bold", size = 13),
          strip.background = element_rect(fill = "grey90"),
          legend.position  = "bottom",
          legend.spacing = unit(0.35, "cm"),
          legend.key = element_rect(colour = "black"),
          legend.text = element_text(size = 8.5, face = "italic"),
          axis.text.x = element_text(size = 13, color = 'black'),
          axis.text.y = element_text(size = 13, color = 'black'),
          legend.title = element_blank()
        )  +
      guides(fill=guide_legend(nrow=6,byrow=TRUE))
        }
  else{
   
    stacked_plot <-
      ggplot(orgs_to_plot, aes(x = Site, y = meanval, fill = taxaplot)) +
      geom_bar(stat = "identity",
               colour = 'black',
               width = 0.5) +
      ylim(0, 100) +
      scale_fill_manual(values = color.list.more)+
      theme_bw() + labs(x = NULL, y = "Relative Abundances (Mean)") +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title       = element_text(face = "bold", size = 13),
        strip.text       = element_text(face = "bold", size = 13),
        strip.background = element_rect(fill = "grey90"),
        legend.position  = "bottom",
        legend.key = element_rect(colour = "black"),
        axis.text.x = element_text(size = 13, color = 'black'),
        axis.text.y = element_text(size = 13, color = 'black'),
        legend.title = element_blank(),
        legend.spacing = unit(0.3, "cm"),
        legend.text=element_text(size=10, face = "italic"),
        legend.box.margin = margin(10, 10, 10, 10),
        legend.key.size = grid::unit(width_scale/50, "inch"),
        legend.key.width = grid::unit(width_scale/50, "inch")
      )  +
      guides(fill=guide_legend(nrow=5,byrow=TRUE))
  }
  return(stacked_plot)
}

# Plot both groups stack

plot_stacked_site_group_both <- function(orgs_to_plot, 
                                    blank_plot=FALSE
                                    ){
  if (blank_plot ==FALSE) {
    orgs_to_plot <- orgs_to_plot %>% filter(Site != 'Blank')
  }
  else{
    orgs_to_plot <- orgs_to_plot
  }
  orgs_to_plot <- orgs_to_plot %>%
    mutate(taxaplot = str_replace_all(taxaplot, 's__', '')) %>% 
    mutate(taxaplot = str_replace_all(taxaplot, '_', ' '))
  stacked_plot <-
    ggplot(orgs_to_plot, aes(x = Type, y = meanval, fill = taxaplot)) +
    geom_bar(stat = "identity",
             colour = 'black',
             width = 0.5) +
    facet_wrap(. ~ Site, scales = 'free') +
    ylim(0, 100) +
    scale_fill_manual(values = color.list.more) +
    theme_bw() + labs(x = NULL, y = "Relative Abundances (Mean)") +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title       = element_text(face = "bold", size = 13),
      strip.text       = element_text(face = "bold", size = 13),
      strip.background = element_rect(fill = "grey90"),
      legend.position  = "bottom",
      legend.spacing = unit(0.35, "cm"),
      legend.key = element_rect(colour = "black"),
      legend.text = element_text(size = 8.5, face = "italic"),
      axis.text.x = element_text(size = 13, color = 'black'),
      axis.text.y = element_text(size = 13, color = 'black'),
      legend.title = element_blank()
    )  +
    guides(fill=guide_legend(nrow=6,byrow=TRUE))
}
  
  
  

# Diversity metrics plot
plot_alpha_site_with_groups <- function(all_alpha)
{
  #select('Site', 'sampletype')
  
  alpha_plot <- all_alpha %>% filter(Site!='Blank') %>%  melt() %>% 
    ggplot(., aes(x=Site, y=value, fill=sampletype))+
    facet_wrap(~variable, scales='free', nrow = 3) +
    geom_boxplot() + scale_fill_manual(values=sampletypecol) +
    labs(fill="Sample Type") + stat_compare_means(method="wilcox.test",
                                                  label = "p.signif")
  
  return(alpha_plot)
}
  
## Profile overview
top_features <- function(tax.profile) {
  if(dim(tax.profile)[[1]] < n_features) {
    tax.profile.fil <- tax.profile
    tax.profile.dat <- tibble::rownames_to_column(tax.profile.fil) %>% 
      reshape2::melt()
  }
  else {
    means <- rowMeans(tax.profile)
    tax.profile.fil <- tax.profile[means>=sort(means, decreasing = TRUE)[n_features], ]
    
    ## renormalize to 100%
    #tax.profile.fil <- data.frame(apply(tax.profile.fil, 2, function(x) x/sum(x)) * 100)
    tax.profile.dat <- tibble::rownames_to_column(tax.profile.fil) %>% 
      reshape2::melt()  
  }
  
  # Arrange rowname based on mean
  tax.profile.dat <- tax.profile.dat %>%
    mutate(rowname = forcats::fct_reorder(rowname, value, .fun = mean))
  return(tax.profile.dat)
}

# Consider non-top features as 'Other', just for genus & species
top_features_other <- function(tax.profile) {
  means <- rowMeans(tax.profile)
  tax.profile.fil <- tax.profile[means>=sort(means, decreasing = TRUE)[n_features], ]
  
  # Add 'Other' to the dataframe
  others <- tax.profile %>% 
    filter(!(row.names(.) %in% rownames(tax.profile.fil)))
  sums <- t(data.frame(colSums(others)))
  rownames(sums) <- 'Other'
  tax.profile.fil <- rbind(tax.profile.fil, sums)
  
  ## convert to long
  tax.profile.dat <- tibble::rownames_to_column(tax.profile.fil) %>% 
    reshape2::melt()
  
  # Arrange rowname based on mean
  tax.profile.dat <- tax.profile.dat %>%
    mutate(rowname = forcats::fct_reorder(rowname, value, .fun = mean))
  return(tax.profile.dat)
}

## plot stacked bar plot for composition of relative abundances
plot_overview <- function(tax.profile.dat, level) {
  ggplot(tax.profile.dat, aes(x=variable, y=value, fill=taxa)) + 
    geom_bar(stat = 'identity') + 
    scale_fill_manual(values=color.list.more) + 
    theme(axis.text.x = element_text(angle = 45, vjust=1, hjust=1)) +
    labs(x="Samples", y="Relative abudances (%)", fill = level)
}

## similar to above but faceted according to category
plot_overview_stratified <- function(tax.profile.dat, metadata, category, level) {
  tmp <- merge(tax.profile.dat, metadata, by.x=2, by.y=1, all.x=TRUE)
  p <- ggplot(tmp, aes(x=variable, y=value, fill=rowname)) + 
    geom_bar(stat = 'identity') + 
    scale_fill_manual(values=color.list, na.value='grey') + 
    theme(axis.text.x = element_text(angle = 45, vjust=1, hjust=1)) +
    labs(x="Samples", y="Relative abudances (%)", fill = level) + 
    facet_grid(as.formula(paste("~", category)), scales = "free_x", space="free")
  return(p)
  
}

## Get basic stats table
get_stats_table <- function(tax.profile) {
  tmp <- merge(top_features(tax.profile), metadata, by.x=2, by.y=1, all.x=TRUE) 
  # Remove ctrl
  #   %>% 
  # filter(variable != 'WME058')
  stats_table <- tmp %>% group_by(Site, rowname) %>% 
    summarize(Mean = mean(value), 
              Median = median(value), 
              Std = sd(value)) %>% 
    mutate(Taxa = rowname) %>% 
    select(Taxa, Mean, Median, Std) %>% 
    arrange(Site, desc(Mean))
  return(stats_table)  
}

# plot alpha diversity per site
plot_alpha_per_site <- function(alpha.dat, alpha_measure) {
  
  p <- ggplot(alpha.dat,
              aes(x=Site, y=div, fill=Site)) + 
    geom_boxplot(outlier.shape = NA) + 
    geom_jitter(size=2, alpha = 0.75) + 
    scale_fill_manual(values=color.list, na.value='grey') + 
    #theme(axis.text.x = element_text(vjust=)) + 
    labs(x=NULL, y=alpha_measure) 
  print(p)
}

# Get basic stats table for alpha diversity
get_stats_div <- function(all_alpha){
  stat_alpha <- all_alpha %>% melt() %>% 
    group_by(Site, sampletype, variable) %>% 
    summarize(Mean = mean(value),
              Median = median(value),
              Std = sd(value))
  return(stat_alpha)
}




# do wilcox test per site for diff cohorts
plot_alpha_with_test_diff_cohorts <- function(alpha.dat.1, alpha.dat.2, 
                                              alpha_measure) {
  combined_alpha <- rbind(alpha.dat.1 %>% mutate(Cohort = 'Asian'),
                          alpha.dat.2 %>% mutate(Cohort = 'Caucasian')) %>% 
    mutate(Site = factor(Site, levels = c('AF', 'Axilla', 'Cheek', 'Scalp')))
  
  combined_alpha_test <- combined_alpha %>% 
    group_by(Site) %>% 
    wilcox_test(div ~ Cohort, detailed = T, conf.level = 0.95) %>% 
    adjust_pvalue(method = 'fdr') %>% 
    add_significance()
  
  combined_alpha_test <- combined_alpha_test %>% add_xy_position(x = 'Site',
                                                                 fun = 'max')
  print(combined_alpha_test)
  p <- ggboxplot(combined_alpha, #add = 'jitter',
                 x = 'Site', y = 'div', fill = 'Cohort',
                 font.label = list(size = font_label),# scales = 'free',
                 xlab = 'Site', ylab = alpha_measure) +
    labs(fill = '') +
    stat_pvalue_manual(combined_alpha_test, size = pval_size) +
    guides(shape = 'none') +
    theme(axis.text = element_text(size = axis_text),
          axis.title = element_text(size = axis_title),
          strip.text = element_text(size = strip_text),
          legend.text = element_text(size = legend_text))
  #legend.position = 'none')
  return(p)
}

#Do permanova

run_permanova <- function(tax.profile, Group1, Group2) {
  #filter tax.profile according to the 2 groups
  metadata_groups <- metadata %>% filter(Group %in% c(Group1, Group2),
                                         Age ==time, Gender == gender)
  tax.profile <- tax.profile %>% dplyr::select(metadata_groups$LibraryID)
  
  res <- adonis(t(tax.profile) ~ Group+ Age, 
                data = metadata_groups %>% 
                  tibble::column_to_rownames('LibraryID') %>% 
                  mutate(Group = as.factor(Group)),
                permutations = 1000,
                method = 'bray')
  return(res)
}

#Define quad cluster
definequadclus <- function(taxa_both_withgenus_css_agem,metadata_both_agem){
  distmetric <- vegdist(t(as.matrix(taxa_both_withgenus_css_agem)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  #browser()
  dat_merged_all <- cmdvals %>% rownames_to_column('LibraryID') %>% 
    left_join(metadata_both_agem)
  dat_merged_all <- dat_merged_all %>% filter(Site != 'Blank') %>% droplevels() %>% 
    mutate(clusterid = 
             case_when(V1 >0 & V2 >0~'A',
                       V1 <0 & V2 >0~'B',
                       V1 <0 & V2 <0~'C',
                       V1 >0 & V2 <0~'D')) %>% 
    mutate(clusterid=factor(clusterid)) %>% column_to_rownames('LibraryID') 
  return(dat_merged_all)}

#Get rand samples
getrandsamples <- function(metadata_both_agem, nchinese, seednum){
  west_age_uniq <- metadata_both_agem %>% 
    filter(sampletype=='Caucasian') %>% select(Age) %>% 
    unique() %>% 
    pull(Age)
  number_of_subjects <- metadata_both_agem %>% 
    filter(sampletype=='Caucasian', Site=='Scalp') %>% 
    select(Age) %>% group_by(Age) %>% 
    summarise(n=n())
  
  sampleidsneeded <- c()
  for (i in seq_along(west_age_uniq)){
    age_currentiter <- west_age_uniq[i]
    #current_age_cn <- metadata_cn$Age
    set.seed(seednum)
    sampleids <- metadata_both_agem %>% 
      filter(sampletype=='Chinese')  %>%
      filter(Age==age_currentiter) %>% 
      select(SampleIDonly) %>% 
      unique() %>% pull(SampleIDonly)
    #print(age_currentiter)
    
    nchinese_work <- nchinese * filter(number_of_subjects, Age == age_currentiter) %>% pull(n)
    print(nchinese_work)
    if (length(sampleids)>=nchinese_work)
    {
      sampleidsrand <- sample(sampleids, nchinese_work) %>% data.frame()
    } 
    else{
      sampleidsrand <- sampleids  %>% data.frame()
    }
    #print(paste0(sampleidsrand, ',', age_currentiter))
    sampleidsneeded <- rbind(sampleidsneeded, sampleidsrand)}
  
  sampleidsneeded %<>%rename('SampleID'= '.')
  return(sampleidsneeded)
}

perform_pcoa_with_trajectories <- function(taxa, metadata, labelneeded=FALSE, agegroup, sidearg, title)
{
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
    left_join(metadata)
  dat_merged_all <- dat_merged_all %>% filter(age_g != 'Blank')
  # geom_density_2d(aes(x = V1, y = V2),
  #                 inherit.aes = FALSE,
  #                 col = 'grey',
  #                 lwd = 0.5) +
  dat_merged_all <- dat_merged_all %>% filter(age_g==agegroup) 
  dat_merged_all_dorsal <-dat_merged_all %>% filter(side==sidearg)
  
  if (sidearg=='Ventral' & agegroup =='Young'){
    row_to_move <- which(grepl('S4-VEN-DY0-POS',dat_merged_all_dorsal$sample_id))
    new_position <- which(grepl('S4-VEN-DY0-PRE',dat_merged_all_dorsal$sample_id)) +1
    row_data <- dat_merged_all_dorsal[row_to_move, ]
    dat_merged_all_dorsal <- dat_merged_all_dorsal[-row_to_move, ]
    dat_merged_all_dorsal <- rbind(dat_merged_all_dorsal[1:(new_position - 1), ], row_data, dat_merged_all_dorsal[new_position:(nrow(dat_merged_all_dorsal) - 1), ])}
  plot_with_trajectories <- ggplot(dat_merged_all_dorsal, aes(x=V1, y=V2, shape=side, label=timepoints))+ 
    geom_point(size=4) + facet_wrap(~subject_id , scales='free_y') +
    theme(legend.position = "none",
          axis.text=element_text(size=20),
          strip.text = element_text(size=20),
          axis.title = element_text(size=24),
          plot.title = element_text(size=24)) +
    geom_segment(aes(xend = ifelse(timepoints == "T4", NA, lead(V1)),
                     yend = ifelse(timepoints == "T4", NA, lead(V2))),
                 arrow = arrow(type = "closed", length = unit(0.1, "inches")),
                 lineend = "round",
                 size = 0.2,
                 colour="red") +
    ggrepel::geom_text_repel(max.overlaps = 20, size=6) +
    ggtitle(title)
  return(plot_with_trajectories)
}

perform_pcoa_oldyoung <- function(taxa, metadata, labelneeded=FALSE, agegroup){
  #browser()
  # Distance metric bray curtishttp://127.0.0.1:27921/graphics/plot_zoom_png?width=1745&height=925
  distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
  cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
  eigen <- cmds$eig / sum(cmds$eig) * 100
  cmdvals <- as.data.frame(cmds$points)
  
  dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
    left_join(metadata)
  #browser()  
  dat_merged_all <- dat_merged_all %>% filter(age_g != 'Blank')
  # geom_density_2d(aes(x = V1, y = V2),
  #                 inherit.aes = FALSE,
  #                 col = 'grey',
  #                 lwd = 0.5) +
  dat_merged_all <- dat_merged_all %>% filter(age_g==agegroup) 
  
  if (labelneeded == TRUE){
    pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, label=subject_id))+ 
      facet_wrap(~age_g, scales = 'free') +
      
      labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
           y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Pre"),
        aes(color=timepoints),
        
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Post"),
        aes(color=timepoints),
        size = 4,
      ) +
      
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T1"),
        aes(color=timepoints),
        size = 4,
      )+
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T2"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T3"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T4"),
        aes(color=timepoints),
        size = 4,
      ) + ggrepel::geom_text_repel(data = subset(dat_merged_all, age_g=='Old'),
                                   hjust=0.2, vjust=0.2, size=5, max.overlaps = 30)+
      theme_bw() +
      scale_color_manual(
        values = c(
          "T0-Pre" = "#7FC97F",
          "T0-Post" = "#BEAED4",
          'T1' =  "#F0027F",
          'T2' = "#FFFF99",
          'T3' = "#386CB0",
          'T4'= "#BF5B17"
        )) + 
      theme(
        
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 12),
        legend.position="bottom",
        legend.title = element_text(size=14, face="bold"),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.title       = element_text(face="bold", size=12),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        strip.text = element_text(size=14),
        plot.title = element_text(hjust = 0.5)
      )   + labs(shape="Position", colour="Site") + 
      ggtitle("PCoA based on Bray Curtis distance")
    
    print(pcoa)}
  else{
    pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, label=subject_id))+ 
      facet_wrap(~age_g, scales = 'free') +
      
      labs(x = paste0('PCoA1 (', round(eigen[1], 1), '%)'),
           y = paste0('PCoA2 (', round(eigen[2], 1), '%)')) + 
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Pre"),
        aes(color=timepoints),
        
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T0-Post"),
        aes(color=timepoints),
        size = 4,
      ) +
      
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T1"),
        aes(color=timepoints),
        size = 4,
      )+
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T2"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T3"),
        aes(color=timepoints),
        size = 4,
      ) +
      geom_point(
        data = subset(dat_merged_all,
                      timepoints == "T4"),
        aes(color=timepoints),
        size = 4,
      ) +
      theme_bw() +
      scale_color_manual(
        values = c(
          "T0-Pre" = "#7FC97F",
          "T0-Post" = "#BEAED4",
          'T1' =  "#F0027F",
          'T2' = "#FFFF99",
          'T3' = "#386CB0",
          'T4'= "#BF5B17"
        )) + 
      theme(
        
        legend.background = element_blank(),
        legend.key = element_blank(),
        legend.text = element_text(size = 12),
        legend.position="bottom",
        legend.title = element_text(size=14, face="bold"),
        panel.grid.major = element_blank(), 
        panel.grid.minor = element_blank(), 
        axis.title       = element_text(face="bold", size=12),
        axis.text.x = element_text(size=12),
        axis.text.y = element_text(size=12),
        strip.text = element_text(size=14),
        plot.title = element_text(hjust = 0.5)
      )   + labs(shape="Position", colour="Site") + 
      ggtitle("PCoA based on Bray Curtis distance")
    
    print(pcoa)
    
  }
  return(pcoa)  
  #ggrepel::geom_text_repel(hjust=0.2, vjust=0.2, size=5, max.overlaps = 30) +
}

plot_pca <- function(pca_lograt_frame, category='Old'){
  # coord_fixed(ratio=lograt_variances[2]/lograt_variances[1])+
  toplot <- pca_lograt_frame %>% filter(age_g == category)
  connect_order <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")
  pca <- ggplot(toplot, aes(x=PC1,y=PC2,shape=side, label=subject_id)) +
    ylab(paste0('PC2 ',round(lograt_variances[2]*100,2),'%'))+
    xlab(paste0('PC1 ',round(lograt_variances[1]*100,2),'%'))+
    
    ggtitle('Log-Ratio PCA Ordination')+
    
    theme_bw() +
    theme(legend.position = "none") +
    
    geom_point(
      data = subset(toplot,
                    timepoints == "T0-Pre"),
      aes(color=timepoints),
      
      size = 4,
    ) +
    geom_point(
      data = subset(toplot,
                    timepoints == "T0-Post"),
      aes(color=timepoints),
      size = 4,
    ) +
    
    geom_point(
      data = subset(toplot,
                    timepoints == "T1"),
      aes(color=timepoints),
      size = 4,
    )+
    geom_point(
      data = subset(toplot,
                    timepoints == "T2"),
      aes(color=timepoints),
      size = 4,
    ) +
    geom_point(
      data = subset(toplot,
                    timepoints == "T3"),
      aes(color=timepoints),
      size = 4,
    ) +
    geom_point(
      data = subset(toplot,
                    timepoints == "T4"),
      aes(color=timepoints),
      size = 4,
    ) + 
    
    
    theme_bw() +
    scale_color_manual(
      values = c(
        "T0-Pre" = "#7FC97F",
        "T0-Post" = "#BEAED4",
        'T1' =  "#F0027F",
        'T2' = "#FFFF99",
        'T3' = "#386CB0",
        'T4'= "#BF5B17"
      )) + 
    theme(
      
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 12),
      legend.position="bottom",
      legend.title = element_text(size=14, face="bold"),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(), 
      axis.title       = element_text(face="bold", size=12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
      strip.text = element_text(size=14),
      plot.title = element_text(hjust = 0.5)
    )   + 
    labs(shape="Position", colour="Site")
  return(pca)}

plot_pca_all <- function(pca_lograt_frame){
  pca_all <- ggplot(pca_lograt_frame, aes(x=PC1, y=PC2, colour=age_g))+ 
    facet_wrap(~side, scales = 'free') +
    ylab(paste0('PC2 ',round(lograt_variances[2]*100,2),'%'))+
    xlab(paste0('PC1 ',round(lograt_variances[1]*100,2),'%'))+
    geom_point(size=3) +
    scale_colour_manual(values=c('red', 'blue'))
  return(pca_all)
}
PCbiplot <- function(PC, x="PC1", y="PC2") {
  # PC being a prcomp object
  
  data <- data.frame(obsnames = row.names(PC$x), PC$x)
  plot <-
    ggplot(data, aes_string(x = x, y = y)) + geom_text(alpha = .4, size = 3, aes(label =
                                                                                   obsnames))
  plot <-
    plot + geom_hline(aes(0), size = .2) + geom_vline(aes(0), size = .2)
  datapc <-
    data.frame(varnames = rownames(PC$rotation), PC$rotation)
  mult <- min((max(data[, y]) - min(data[, y]) / (max(datapc[, y]) - min(datapc[, y]))),
              (max(data[, x]) - min(data[, x]) / (max(datapc[, x]) - min(datapc[, x]))))
  datapc <- transform(datapc,
                      v1 = .7 * mult * (get(x)),
                      v2 = .7 * mult * (get(y)))
  plot <-
    plot + coord_equal() + geom_text(
      data = datapc,
      aes(x = v1, y = v2, label = varnames),
      size = 5,
      vjust = 1,
      color = "red"
    )
  plot <-
    plot + geom_segment(
      data = datapc,
      aes(
        x = 0,
        y = 0,
        xend = v1,
        yend = v2
      ),
      arrow = arrow(length = unit(0.2, "cm")),
      alpha = 0.75,
      color = "red"
    )
  plot
}
plot_pca_with_trajectories <- function(pca_lograt_frame, agegroup, sidearg, title)
{
  toplot <- pca_lograt_frame %>% filter(age_g == agegroup & side == sidearg)
  if (sidearg=='Ventral' & agegroup =='Young'){
    row_to_move <-
      which(grepl('S4-VEN-DY0-POS', toplot$sample_id))
    new_position <-
      which(grepl('S4-VEN-DY0-PRE', toplot$sample_id)) + 1
    row_data <- toplot[row_to_move,]
    toplot <- toplot[-row_to_move,]
    toplot <-
      rbind(toplot[1:(new_position - 1),], row_data, 
            toplot[new_position:(nrow(toplot) - 1),])}
  
  plot_with_trajectories <- ggplot(toplot, aes(x=PC1, y=PC2, shape=side,
                                               label=timepoints))+ 
    geom_point(size=6) + facet_wrap(~subject_id , scales='free') +
    theme(legend.position = "none",
          axis.text=element_text(size=20),
          strip.text = element_text(size=20),
          axis.title = element_text(size=24),
          plot.title = element_text(size=24)) +
    geom_segment(aes(xend = ifelse(timepoints == "T4", NA, lead(PC1)),
                     yend = ifelse(timepoints == "T4", NA, lead(PC2))),
                 arrow = arrow(type = "closed", length = unit(0.2, "inches")),
                 lineend = "round",
                 size = 0.2,     
                 colour="red") +
    ggrepel::geom_text_repel(max.overlaps = 10, size=6) +
    ggtitle(title)
  return(plot_with_trajectories)
}
conflicted::conflicts_prefer(stats::cor)
# filterprofilesspecies <- function(taxa, num)
# {
#   taxa[taxa < 0.1] <- 0
#   taxa_sd <- taxa %>%
#     rownames_to_column('taxa') %>% 
#     melt(variable.name = 'library_id') %>% 
#     left_join(metadata_all, by='library_id') %>% 
#     select(c('taxa',  'value', 'conc_ng_u_l'))%>% group_by(taxa) %>% 
#     summarize(sd=sd(as.numeric(value)),
#               mean=mean(as.numeric(value)),
#               cor=cor(as.numeric(value),as.numeric(conc_ng_u_l)),
#               count_nonzero=sum(value > 0))
#   #browser()
#   taxa_to_remove <- taxa_sd %>% filter(count_nonzero < num)
#   taxa.fil <- taxa[!rownames(taxa) %in% taxa_to_remove$taxa,]
#   return(list(taxa.fil, taxa_sd))
# }
plot_pca <- function(pca_lograt_frame, category='Old'){
  # coord_fixed(ratio=lograt_variances[2]/lograt_variances[1])+
  toplot <- pca_lograt_frame %>% filter(age_g == category)
  connect_order <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")
  pca <- ggplot(toplot, aes(x=PC1,y=PC2,shape=side, label=subject_id)) +
    ylab(paste0('PC2 ',round(lograt_variances[2]*100,2),'%'))+
    xlab(paste0('PC1 ',round(lograt_variances[1]*100,2),'%'))+
    
    ggtitle('Log-Ratio PCA Ordination')+
    
    theme_bw() +
    theme(legend.position = "none") +
    
    geom_point(
      data = subset(toplot,
                    timepoints == "T0-Pre"),
      aes(color=timepoints),
      
      size = 4,
    ) +
    geom_point(
      data = subset(toplot,
                    timepoints == "T0-Post"),
      aes(color=timepoints),
      size = 4,
    ) +
    
    geom_point(
      data = subset(toplot,
                    timepoints == "T1"),
      aes(color=timepoints),
      size = 4,
    )+
    geom_point(
      data = subset(toplot,
                    timepoints == "T2"),
      aes(color=timepoints),
      size = 4,
    ) +
    geom_point(
      data = subset(toplot,
                    timepoints == "T3"),
      aes(color=timepoints),
      size = 4,
    ) +
    geom_point(
      data = subset(toplot,
                    timepoints == "T4"),
      aes(color=timepoints),
      size = 4,
    ) + 
    
    
    theme_bw() +
    scale_color_manual(
      values = c(
        "T0-Pre" = "#7FC97F",
        "T0-Post" = "#BEAED4",
        'T1' =  "#F0027F",
        'T2' = "#FFFF99",
        'T3' = "#386CB0",
        'T4'= "#BF5B17"
      )) + 
    theme(
      
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.text = element_text(size = 12),
      legend.position="bottom",
      legend.title = element_text(size=14, face="bold"),
      panel.grid.major = element_blank(), 
      panel.grid.minor = element_blank(), 
      axis.title       = element_text(face="bold", size=12),
      axis.text.x = element_text(size=12),
      axis.text.y = element_text(size=12),
      strip.text = element_text(size=14),
      plot.title = element_text(hjust = 0.5)
    )   + 
    labs(shape="Position", colour="Site")
  return(pca)}
plot_pca_all <- function(pca_lograt_frame){
  pca_all <- ggplot(pca_lograt_frame, aes(x=PC1, y=PC2, colour=age_g))+ 
    facet_wrap(~side, scales = 'free') +
    ylab(paste0('PC2 ',round(lograt_variances[2]*100,2),'%'))+
    xlab(paste0('PC1 ',round(lograt_variances[1]*100,2),'%'))+
    geom_point(size=3) +
    scale_colour_manual(values=c('red', 'blue'))
  return(pca_all)
}
PCbiplot <- function(PC, x="PC1", y="PC2") {
  # PC being a prcomp object
  browser()
  data <- data.frame(obsnames=row.names(PC$x), PC$x)
  plot <- ggplot(data, aes_string(x=x, y=y)) + geom_text(alpha=.4, size=3, aes(label=obsnames))
  plot <- plot + geom_hline(aes(0), size=.2) + geom_vline(aes(0), size=.2)
  datapc <- data.frame(varnames=rownames(PC$rotation), PC$rotation)
  mult <- min(
    (max(data[,y]) - min(data[,y])/(max(datapc[,y])-min(datapc[,y]))),
    (max(data[,x]) - min(data[,x])/(max(datapc[,x])-min(datapc[,x])))
  )
  datapc <- transform(datapc,
                      v1 = .7 * mult * (get(x)),
                      v2 = .7 * mult * (get(y))
  )
  plot <- plot + coord_equal() + geom_text(data=datapc, aes(x=v1, y=v2, label=varnames), size = 5, vjust=1, color="red")
  plot <- plot + geom_segment(data=datapc, aes(x=0, y=0, xend=v1, yend=v2), arrow=arrow(length=unit(0.2,"cm")), alpha=0.75, color="red")
  plot
}
plot_pca_with_trajectories <- function(pca_lograt_frame, agegroup, sidearg, title)
{
  toplot <- pca_lograt_frame %>% filter(age_g == agegroup & side == sidearg)
  if (sidearg=='Ventral' & agegroup =='Young'){
    row_to_move <-
      which(grepl('S4-VEN-DY0-POS', toplot$sample_id))
    new_position <-
      which(grepl('S4-VEN-DY0-PRE', toplot$sample_id)) + 1
    row_data <- toplot[row_to_move,]
    toplot <- toplot[-row_to_move,]
    toplot <-
      rbind(toplot[1:(new_position - 1),], row_data, 
            toplot[new_position:(nrow(toplot) - 1),])}
  
  plot_with_trajectories <- ggplot(toplot, aes(x=PC1, y=PC2, shape=side,
                                               label=timepoints))+ 
    geom_point(size=6) + facet_wrap(~subject_id , scales='free') +
    theme(legend.position = "none",
          axis.text=element_text(size=20),
          strip.text = element_text(size=20),
          axis.title = element_text(size=24),
          plot.title = element_text(size=24)) +
    geom_segment(aes(xend = ifelse(timepoints == "T4", NA, lead(PC1)),
                     yend = ifelse(timepoints == "T4", NA, lead(PC2))),
                 arrow = arrow(type = "closed", length = unit(0.2, "inches")),
                 lineend = "round",
                 size = 0.2,     
                 colour="red") +
    ggrepel::geom_text_repel(max.overlaps = 10, size=6) +
    ggtitle(title)
  return(plot_with_trajectories)
}

perform_pcoa_side_sep <-  function(taxa, metadata, labelneeded=FALSE){
    #browser()
    # Distance metric bray curtishttp://127.0.0.1:27921/graphics/plot_zoom_png?width=1745&height=925
    distmetric <- vegdist(t(as.matrix(taxa)), method = "bray")
    cmds <- cmdscale(distmetric, k = 3, eig = TRUE)
    eigen <- cmds$eig / sum(cmds$eig) * 100
    cmdvals <- as.data.frame(cmds$points)
    
    dat_merged_all <- cmdvals %>% rownames_to_column('library_id') %>% 
      left_join(metadata)
    #browser()  
    dat_merged_all <- dat_merged_all %>% filter(age_g != 'Blank')
    pcoa <- ggplot(dat_merged_all, aes(x=V1, y=V2, shape=side, colour=timepoints, label=subject_id))+ 
      facet_wrap(~age_g, scales = 'free') + geom_point(size=4)
    }
