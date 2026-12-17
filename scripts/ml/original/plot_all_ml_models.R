rm(list=ls())
source(here('scripts', 'fig_theme.R'))
pacman::p_load(tidyverse, here)
tewl_incremental <- read.csv(here('scripts','tewl_incremental.csv'))
hydration_incremental <- read.csv(here('scripts','hydration_incremental.csv'))
sc_incremental <- read.csv(here('scripts','sc_incremental.csv'))

all_incremental <- rbind(tewl_incremental %>% mutate(param='tewl'),
                         hydration_incremental %>% mutate(param='hydration'),
                         sc_incremental %>% mutate(param='sc'))
hyd_filt <- hydration_incremental %>% arrange(MAE) %>%
  filter(overfit_risk == 'N')  %>% head(5) %>% mutate(pred_param = 'Hydration')  %>%
  mutate(clean_time_point = str_remove(Time_Point, "_")) %>%
  mutate(tp_feature = paste0(Feature_Set,": ", clean_time_point))

tewl_filt <- tewl_incremental %>% arrange(MAE) %>%
  filter(overfit_risk == 'N')  %>% head(5) %>% mutate(pred_param = 'TEWL')  %>%
  mutate(clean_time_point = str_remove(Time_Point, "_")) %>%
  mutate(tp_feature = paste0(Feature_Set,": ", clean_time_point))

sc_filt <- sc_incremental %>% arrange(MAE) %>%
  filter(overfit_risk == 'N')  %>% head(5) %>% mutate(pred_param = 'SC')  %>%
  mutate(clean_time_point = str_remove(Time_Point, "_")) %>%
  mutate(tp_feature = paste0(Feature_Set,": ", clean_time_point))

all_filt <- rbind(hyd_filt, tewl_filt, sc_filt)
all_filt$Num_Features <- as.factor(all_filt$Num_Features)
# c("goldenrod", "coral","forestgreen", "orchid4",
#   "cornflowerblue")
all_filt$percentMAE <- 100 * all_filt$MAE
incremental_features <- ggplot(all_filt, aes(y= tp_feature, x=percentMAE, fill=Num_Features)) +
  geom_bar(stat = "identity", width = 0.5) +
  scale_fill_manual(values=color_palette) + theme_bw()  + 
  theme(legend.text = element_text(size=14),
        legend.title = element_text(face='bold',size=16),
        axis.text = element_text(size=14), # Rotate labels
        axis.text.x=element_text(angle=90),
        plot.margin = unit(c(1, 1, 1, 1), "cm") ,
        strip.text = element_text(size=14),
        plot.title = element_text(size=14, face='bold', hjust = 0.5)) +
  ggtitle('T4 prediction (Incremental addition)') +
  ylab('') + xlab('Mean Absolute Error (MAE) ') +
  # Add the text labels on top of the bars
  geom_text(aes(label = round(percentMAE,3)), 
            hjust =1, 
            vjust = 0,
            size = 6, # Adjust the size of the text
            color = "black")+ facet_wrap(pred_param~Model, scales='free') +
  coord_cartesian(clip = "off")
pacman::p_load(ggpattern)

library(ggpattern)

one_plot_incremental <- ggplot(all_filt, aes(y = tp_feature, x = percentMAE, 
                                             fill = Num_Features)) +
  geom_bar_pattern(
    aes(pattern = Model, pattern_angle = Model),
    stat = "identity",
    position = "dodge", # This is the key change
    width = 0.6,
    pattern_fill = "white", 
    pattern_spacing = 0.025,
    pattern_density = 0.4,
    
  )  +
  scale_fill_manual(values = color_palette)+
  theme_bw() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(face = 'bold', size = 16),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size=14),
    strip.text = element_text(size = 14),
    plot.title = element_text(size = 14, face = 'bold', hjust = 0.5)
  ) +
  ggtitle('T4 prediction (Incremental addition)') +
  ylab('') +
  xlab('Mean Absolute Error (MAE) %  ') +
  facet_grid(~ pred_param, scales = 'free') 
  


#makeedtiableppt(incremental_features, 'incremental_features.pptx', width=14, 
               # height = 9)
# Combos
conflicted::conflicts_prefer(dplyr::filter)
tewl_combo_1 <- read.csv(here('scripts', 'tewl_combo_1.csv'))
hydration_combo_1 <- read.csv(here('scripts','hydration_combo_1.csv'))
sc_combo_1 <- read.csv(here('scripts','sc_combo_1.csv'))

ranked_combinations_tewl <- tewl_combo_1 %>%
  mutate(pred_param = 'tewl') %>% 
  mutate(Num_Features = as.factor(Num_Features)) %>% 
  arrange(MAE_test) %>%
  filter(overfit_risk == 'N')  %>% head(5)

ranked_combinations_hydration <- hydration_combo_1 %>%
  mutate(pred_param = 'hydration') %>% 
  mutate(Num_Features = as.factor(Num_Features)) %>% 
  arrange(MAE_test) %>%
  filter(overfit_risk == 'N')  %>% head(5)

ranked_combinations_sc <- sc_combo_1 %>%
  mutate(pred_param = 'sc') %>% 
  mutate(Num_Features = as.factor(Num_Features)) %>% 
  arrange(MAE_test) %>%
  filter(overfit_risk == 'N')  %>% head(5)

all_combo <- rbind(ranked_combinations_hydration, ranked_combinations_sc, ranked_combinations_tewl)

combo_features <- ggplot(all_combo, aes(y= Combination_ID, x=MAE_test, fill=Num_Features)) +
  geom_bar(stat = "identity", width = 0.5) +
  scale_fill_manual(values=color_palette) + theme_bw()  + 
  theme(legend.text = element_text(size=14),
        legend.title = element_text(face='bold',size=16),
        axis.text = element_text(size=14), # Rotate labels
        axis.text.x=element_text(angle=90),
        plot.margin = unit(c(1, 1, 1, 1), "cm") ,
        strip.text = element_text(size=14),
        plot.title = element_text(size=14, face='bold', hjust = 0.5)) +
  ggtitle('T4 prediction (Combination of features)') +
  ylab('') + xlab('Mean Absolute Error (MAE) ') +
  # Add the text labels on top of the bars
  geom_text(aes(label = round(MAE_test,3)), 
            hjust =1, 
            vjust = 0,
            size = 6, # Adjust the size of the text
            color = "black")+ facet_wrap(pred_param~Model, scales='free') 

combo_features
#makeedtiableppt(combo_features, 'combo_features.pptx', width=14, 
               # height = 9)
all_combo$percentMAE <- 100 * all_combo$MAE_test
one_plot_incremental <- ggplot(all_combo, aes(y = Combination_ID,
                                              x = percentMAE,
                                              fill = Num_Features)) +
  geom_bar_pattern(
    aes(pattern = Model, pattern_angle = Model),
    stat = "identity",
    position = "dodge", # This is the key change
    width = 0.6,
    pattern_fill = "white", 
    pattern_spacing = 0.025,
    pattern_density = 0.4,
    
  )  +
  scale_fill_manual(values = color_palette)+
  theme_bw() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(face = 'bold', size = 16),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size=14),
    strip.text = element_text(size = 14),
    plot.title = element_text(size = 14, face = 'bold', hjust = 0.5)
  ) +
  ggtitle('T4 prediction (Combination of features)') +
  ylab('') +
  xlab('Mean Absolute Error (MAE) %  ') +
  facet_grid(~ pred_param, scales = 'free') +
  geom_text(aes(label = round(percentMAE,3)), 
            hjust =1, 
            vjust = -0.75,
            size = 4, # Adjust the size of the text
            color = "black")
one_plot_incremental

# Separate  ones

all_merged <- rbind(all_filt %>% select(tp_feature,Model,formula, percentMAE, Num_Features, pred_param) %>% 
                      mutate(method='Incremental'),
                    all_combo %>% select(Combination_ID,Model,Features_string, percentMAE, Num_Features, pred_param) %>% 
                      rename(tp_feature=Combination_ID, formula= Features_string) %>% mutate(method='Combination')) %>% 
  mutate(pred_param = tolower(pred_param)) %>% 
  mutate(Method = case_when(grepl('random', Model, ignore.case = TRUE)~'Random Forest',
         grepl('^l', Model, ignore.case = TRUE)~'Linear Model',
TRUE~'Gradient Boosting')) %>% 
  mutate(Num_Features=as.factor(Num_Features)) %>% 
  mutate(tp_feature = str_replace(tp_feature, "combo(\\d+)", "Combo \\1"))


##  Hydration
library(scales)
color.alpha <- alpha(color.list.more, alpha=0.5)

hydration_all_merged <- all_merged %>% filter(pred_param=='hydration')
write.csv(all_merged, "all_merged_for_ppt.csv", sep = ",", row.names = FALSE, quote = TRUE)


hydration_plot <- ggplot(hydration_all_merged, aes(y = tp_feature,
                      x = percentMAE,
                      fill = Num_Features)) +
  geom_bar_pattern(
    aes(pattern = Method, pattern_angle = Method),
    stat = "identity",
    position = "dodge", # This is the key change
    width = 0.3,linewidth = 0.65, color="black",
    pattern_fill = "white", 
    pattern_spacing = 0.025,
    pattern_density = 0.25,
    pattern_angle=90
    
  )  +
  scale_pattern_manual(values = c(
    "Gradient Boosting" = "stripe",
    "Linear Model" = "circle", 
    "randomforest" = "none" 
  ))+
  scale_fill_manual(values = color.alpha)+
  theme_bw() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(face = 'bold', size = 16),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size=14),
    strip.text = element_text(size = 14),
    plot.title = element_text(size = 14, face = 'bold', hjust = 0.5),
    axis.title = element_text(size=14)
  ) +
  scale_x_continuous(breaks=scales::pretty_breaks(n=6))+
  ggtitle('T4 prediction (Hydration) - Top 5 models') +
  ylab('') +
  xlab('Mean Absolute Error (MAE) %  ') +
  facet_wrap(~ method, scales = 'free') +
  geom_text(aes(label = round(percentMAE,2)), 
            hjust =1, 
            vjust = -1.25,
            size = 5, # Adjust the size of the text
            color = "black")+coord_cartesian(clip = "off")
makeedtiableppt(hydration_plot, 'hydration_incremental_combined.pptx', width=12, height = 6)


sc_all_merged <- all_merged %>% filter(pred_param=='sc')


sc_plot <- ggplot(sc_all_merged, aes(y = tp_feature,
                                                   x = percentMAE,
                                                   fill = Num_Features)) +
  geom_bar_pattern(
    aes(pattern = Method, pattern_angle = Method),
    stat = "identity",
    position = "dodge", # This is the key change
    width = 0.3,linewidth = 0.65, color="black",
    pattern_fill = "white", 
    pattern_spacing = 0.025,
    pattern_density = 0.25,
    pattern_angle=90
    
  )  +
  scale_pattern_manual(values = c(
    "Gradient Boosting" = "stripe",
    "Linear Model" = "circle", 
    "randomforest" = "none" 
  ))+
  scale_fill_manual(values = color.alpha)+
  theme_bw() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(face = 'bold', size = 16),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size=14),
    strip.text = element_text(size = 14),
    plot.title = element_text(size = 14, face = 'bold', hjust = 0.5),
    axis.title = element_text(size=14)
  ) +
  scale_x_continuous(breaks=scales::pretty_breaks(n=6))+
  ggtitle('T4 prediction (SC) - Top 5 models') +
  ylab('') +
  xlab('Mean Absolute Error (MAE) %  ') +
  facet_wrap(~ method, scales = 'free') +
  geom_text(aes(label = round(percentMAE,2)), 
            hjust =1, 
            vjust = -1.25,
            size = 5, # Adjust the size of the text
            color = "black")+coord_cartesian(clip = "off")
makeedtiableppt(sc_plot, 'sc_incremental_combined.pptx', width=12, height = 6)

tewl_all_merged <- all_merged %>% filter(pred_param=='tewl')

tewl_plot <- ggplot(tewl_all_merged, aes(y = tp_feature,
                                     x = percentMAE,
                                     fill = Num_Features)) +
  geom_bar_pattern(
    aes(pattern = Method, pattern_angle = Method),
    stat = "identity",
    position = "dodge", # This is the key change
    width = 0.3,linewidth = 0.65, color="black",
    pattern_fill = "white", 
    pattern_spacing = 0.025,
    pattern_density = 0.25,
    pattern_angle=90
    
  )  +
  scale_pattern_manual(values = c(
    "Gradient Boosting" = "stripe",
    "Linear Model" = "circle", 
    "randomforest" = "none" 
  ))+
  scale_fill_manual(values = color.alpha)+
  theme_bw() +
  theme(
    legend.text = element_text(size = 14),
    legend.title = element_text(face = 'bold', size = 16),
    axis.text = element_text(size = 14),
    axis.text.x = element_text(size=14),
    strip.text = element_text(size = 14),
    plot.title = element_text(size = 14, face = 'bold', hjust = 0.5),
    axis.title = element_text(size=14)
  ) +
  scale_x_continuous(breaks=scales::pretty_breaks(n=6))+
  ggtitle('T4 prediction (TEWL) - Top 5 models') +
  ylab('') +
  xlab('Mean Absolute Error (MAE) %  ') +
  facet_wrap(~ method, scales = 'free') +
  geom_text(aes(label = round(percentMAE,2)), 
            hjust =1, 
            vjust = -1.25,
            size = 5, # Adjust the size of the text
            color = "black")+coord_cartesian(clip = "off")
makeedtiableppt(tewl_plot, 'tewl_incremental_combined.pptx', width=12, height = 6)
