library(dplyr)
library(stringr)
library(fmsb)
library(scales)

# Raw data
df <- data.frame(
  Feature = c("Hydration", "SC", "TEWL"),
  Predictors = c(
    "hydration_T1, hydration_T0_Pre , tewl_T0_Post",
    "sc_thickness_T0_Pre, sc_thickness_T2, simpson_T2, Brevundimonas_sp._PAMC22021_T0_Post, shannon_T2",
    "tewl_T0_Pre, hydration_T2, Dermacoccus_nishinomiyaensis_T3"
  ),
  stringsAsFactors = FALSE
)

# Map each predictor to FeatureType and Stage
map_feature_stage <- function(feature) {
  feature <- str_trim(feature)
  
  # Stage
  stage <- ifelse(str_detect(feature, "_T0_Pre|_T0_Post"), "Baseline",
                  ifelse(str_detect(feature, "_T1|_T2"), "Early",
                         ifelse(str_detect(feature, "_T3"), "Late", NA)))
  
  # Feature type
  type <- ifelse(str_detect(feature, "sc_|SC"), "SC",
                 ifelse(str_detect(feature, "tewl"), "TEWL",
                        ifelse(str_detect(feature, "hydration"), "Hydration", "Microbial")))
  
  paste(type, stage, sep = "_")
}

# Count proportions per axis
df_stages <- df %>%
  rowwise() %>%
  mutate(stage_counts = list(table(sapply(str_split(Predictors, ",")[[1]], map_feature_stage)))) %>%
  mutate(total = sum(stage_counts)) %>%
  mutate(stage_props = list(stage_counts/total)) %>%
  select(Feature, stage_props)

# Define axes in desired order
axes <- c("SC_Baseline","SC_Early","SC_Late",
          "TEWL_Baseline","TEWL_Early","TEWL_Late",
          "Microbial_Baseline","Microbial_Early","Microbial_Late",
          "Hydration_Baseline","Hydration_Early","Hydration_Late")

# Build radar data frame
df_radar <- sapply(axes, function(ax) {
  sapply(df_stages$stage_props, function(x) ifelse(ax %in% names(x), x[ax], 0))
})
df_radar <- as.data.frame(df_radar)
rownames(df_radar) <- df$Feature

# Add max/min for fmsb
df_radar <- rbind(max=rep(1,ncol(df_radar)), min=rep(0,ncol(df_radar)), df_radar)

colors_border <- c("#00AFBB", "#E7B800", "#FC4E07")
colors_fill <- c(alpha("#00AFBB",0.25), alpha("#E7B800",0.25), alpha("#FC4E07",0.25))
#pty = 32,
 radarchart(df_radar,
           
           pcol = colors_border,
           pfcol = colors_fill,
           plwd = 2,
           cglcol = "grey",
           cglty = 1,
           plty = 1,
           cglwd = 0.8,
           axislabcol = "black",
           vlcex = 1.05,
           title = ""
)
 #Feature contribution to T4 predictions
legend(x="right", legend=rownames(df_radar)[-c(1,2)], 
       col=colors_border, lwd=2, bty="n")


create_beautiful_radarchart <- function(data, color = "#00AFBB", 
                                        vlabels = colnames(data), vlcex = 0.7,
                                        caxislabels = NULL, title = NULL, ...){
  radarchart(
    data, 
    # Customize the polygon
    pcol = color, pfcol = scales::alpha(color, 0.5), plwd = 2, plty = 1,
    # Customize the grid
    cglcol = "grey", cglty = 1, cglwd = 0.8,
    # Customize the axis
    axislabcol = "grey", 
    # Variable labels
    vlcex = vlcex, vlabels = vlabels,
    caxislabels = caxislabels, title = title, ...
  )
}
create_beautiful_radarchart(df_radar,color = c("#00AFBB", "#E7B800", "#FC4E07"))
# ,
#                             pcol =c("#00AFBB", "#E7B800", "#FC4E07"))
legend(x="bottom", legend=rownames(df_radar)[-c(1,2)], 
       col=colors_border, lwd=2, bty="n")

legend(
  x = "bottom", legend = rownames(df_radar[-c(1,2),]), horiz = TRUE,
  bty = "n",  col = c("#00AFBB", "#E7B800", "#FC4E07"),
  text.col = "black", cex = 1, pt.cex = 1.5
)
