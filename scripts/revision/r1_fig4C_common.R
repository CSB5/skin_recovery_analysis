# r1_fig4C_common.R ------------------------------------------------------------
# Shared set-up for the Reviewer 1 / Figure 4C responses. Sourced by
#   r1_fig4C_full_composition.R   (complete composition, mean vs individual variation)
#   r1_fig4C_group_separation.R   (are the six groups distinct? PCoA, silhouette, stability)
# Nothing here changes existing files: it reads data/ and results/ only, and
# re-uses the code of figure4.Rmd (same inputs, same marker-taxa selection) so
# the numbers match Figure 4C. Outputs go to scripts/revision/reviewer1_fig4C_results/.
# ------------------------------------------------------------------------------

pkgs <- c("tidyverse", "reshape2", "here", "vegan", "pROC", "ggpubr", "patchwork", "cluster")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
suppressPackageStartupMessages(for (p in pkgs) library(p, character.only = TRUE))

# Make the dplyr verbs win over MASS / reshape2 / etc.
select <- dplyr::select; filter <- dplyr::filter; rename <- dplyr::rename
summarise <- dplyr::summarise; count <- dplyr::count; mutate <- dplyr::mutate
slice_max <- dplyr::slice_max

set.seed(100)
res_dir <- Sys.getenv("R1_RES_DIR", unset = here("scripts", "revision", "reviewer1_fig4C_results"))
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
source(here("scripts", "fig_theme.R"))   # colour palettes only; read-only

# ---- Data (as in figure4.Rmd) --------------------------------------------------
load(here("data", "taxa_lvmh_all.RData"))      # tax.s.profile.bracken.fil.renorm
load(here("data", "metadata_final.Rdata"))     # metadata_all_final
metadata_all_final <- metadata_all_final %>% ungroup()
required_labels <- readRDS(here("results", "metadata.withgrp.Apr15.RDS")) %>% ungroup()

group_levels <- c("U-H", "U-L", "IS-H", "IS-L", "RS-H", "RS-L")
status_to_group <- c("1" = "U-H", "6" = "U-L", "3" = "IS-H", "2" = "IS-L", "4" = "RS-H", "5" = "RS-L")
group_colours <- c("U-H" = "#E69F00", "U-L" = "#7F7F7F", "IS-H" = "#009E73",
                   "IS-L" = "#0072B2", "RS-H" = "#F0E442", "RS-L" = "#AA3377")
tp_levels <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")
time_labels <- c("T0-Pre" = "0h-Pre", "T0-Post" = "0h-Post", "T1" = "6h", "T2" = "24h", "T3" = "48h", "T4" = "72h")

# One row per library that belongs to a stability group (blanks have no group)
meta <- required_labels %>%
  filter(!is.na(status)) %>%
  transmute(library_id, subject_id, side, age_g,
            timepoints = factor(timepoints, levels = tp_levels),
            status = as.character(status),
            group = factor(status_to_group[status], levels = group_levels),
            series = paste0(subject_id, "_", side))
stopifnot(nrow(meta) == 432, n_distinct(meta$series) == 72)

# ---- Marker taxa of Figure 4C (same code as figure4.Rmd, chunk taxa-features/-roc) ----
tax_woblank <- tax.s.profile.bracken.fil.renorm %>%
  select(-c(metadata_all_final %>% filter(age_g == "Blank") %>% pull(library_id)))
tax_woblank <- tax_woblank[rowSums(tax_woblank) != 0, ]
filtered_taxa <- rowMeans(tax_woblank)
filtered_taxa_profile <- tax_woblank[names(filtered_taxa[filtered_taxa > 0.1]), ]

filtered_taxa_profile_rf <- filtered_taxa_profile %>%
  t() %>% data.frame() %>% rownames_to_column("library_id") %>%
  left_join(required_labels %>% select(library_id, timepoints, status), by = "library_id") %>%
  mutate(status = as.factor(status))
taxa_cols <- setdiff(names(filtered_taxa_profile_rf), c("library_id", "timepoints", "status"))

mean_abundances_feat <- filtered_taxa_profile_rf %>%
  pivot_longer(all_of(taxa_cols), names_to = "variable", values_to = "value") %>%
  group_by(timepoints, variable, status) %>% summarise(mean_ab = mean(value), .groups = "drop") %>%
  group_by(timepoints, status) %>% slice_max(order_by = mean_ab, n = 5, with_ties = FALSE) %>% ungroup()

var_per_group <- map_dfr(levels(filtered_taxa_profile_rf$status), function(s) {
  taxa_s <- mean_abundances_feat %>% filter(status == s) %>% pull(variable) %>% unique()
  filtered_taxa_profile_rf %>% filter(status == s) %>% select(status, all_of(taxa_s)) %>%
    pivot_longer(-status, names_to = "variable", values_to = "value") %>%
    mutate(variable = factor(variable, levels = taxa_s)) %>%
    group_by(status, variable) %>% summarise(variance = var(value), .groups = "drop") %>%
    mutate(variable = as.character(variable))
})
df_rf_abdt5 <- var_per_group %>% pivot_wider(names_from = variable, values_from = variance, values_fill = 0)

get_per_group_importance <- function(df_rf) {
  map_dfr(levels(df_rf$status), function(cls) {
    y_true <- as.factor(ifelse(df_rf$status == cls, cls, paste0("Not_", cls)))
    auc_list <- sapply(setdiff(names(df_rf), "status"), function(feature) {
      r <- tryCatch(pROC::roc(response = y_true, predictor = df_rf[[feature]], quiet = TRUE), error = function(e) NULL)
      if (inherits(r, "roc")) tryCatch(as.numeric(pROC::auc(r)), error = function(e) NA) else NA
    })
    data.frame(Taxon = names(auc_list), AUC = unname(auc_list), Class = cls) %>% arrange(desc(AUC))
  })
}
top_features_per_group <- get_per_group_importance(df_rf_abdt5)
auc_cutoff <- c("1" = 0.8, "2" = 0.8, "3" = 0.8, "4" = 0.8, "5" = 0.8, "6" = 0.79)
sp4c <- map_dfr(names(auc_cutoff), function(s)
  top_features_per_group %>% filter(Class == s, AUC > auc_cutoff[[s]]) %>%
    transmute(status = s, group = factor(status_to_group[s], levels = group_levels), Taxon))
org_levels <- unique(sp4c$Taxon)   # order in which Fig 4C assigns colours

# ---- Theta (Yue-Clayton) between consecutive time points (figure4.Rmd, chunk theta) ----
getYC <- function(fn) {
  yc.dist <- vegan::designdist(fn, method = "J/(A+B-J)", terms = "quadratic", abcd = FALSE)
  m <- as.matrix(yc.dist)
  mt <- metadata_all_final %>% select(subject_id, library_id, age_g, side, timepoints)
  reshape2::melt(m)[reshape2::melt(upper.tri(m))$value, ] %>%
    rename("library_id" = "Var1") %>% left_join(mt, by = "library_id") %>%
    rename(library_id_1 = library_id, age_g_1 = age_g, side_1 = side, timepoints_1 = timepoints, subject_id_1 = subject_id) %>%
    rename("library_id" = "Var2") %>% left_join(mt, by = "library_id") %>%
    rename(library_id_2 = library_id, age_g_2 = age_g, side_2 = side, timepoints_2 = timepoints, subject_id_2 = subject_id)
}
consecutive_pairs <- function(yc_index) {
  pairs <- c("T0-Pre|T0-Post", "T0-Post|T1", "T1|T2", "T2|T3", "T3|T4",
             "T0-Post|T0-Pre", "T1|T0-Post", "T2|T1", "T3|T2", "T4|T3")
  yc_index %>% filter(subject_id_1 == subject_id_2, side_1 == side_2) %>%
    filter(paste(timepoints_1, timepoints_2, sep = "|") %in% pairs)
}
fn <- tax.s.profile.bracken.fil.renorm %>%
  select(metadata_all_final %>% filter(!is.na(side)) %>% pull(library_id)) %>% t()
filtered_timepoints <- consecutive_pairs(getYC(fn)) %>%
  transmute(subside = paste0(subject_id_1, "_", side_1), timepoints_1 = timepoints_2, value)
data_wide <- dcast(filtered_timepoints, subside ~ timepoints_1, value.var = "value") %>%
  column_to_rownames("subside")
