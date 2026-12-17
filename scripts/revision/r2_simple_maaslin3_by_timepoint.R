# r2_simple_maaslin3_by_timepoint.R -- MaAsLin3 on HUMAnN3 pathways at each time point,
# like the original LEfSe (one comparison of the stability groups per time point).
# At one time point every person has two samples (dorsal, ventral), so a person
# random effect accounts for the repeated measurements.
library(tidyverse); library(here); library(maaslin3)

out_dir <- here("scripts", "revision", "maaslin3_pathways_by_timepoint")
tps <- c("T0-Pre" = "t0_pre", "T0-Post" = "t0_post", "T1" = "t1", "T2" = "t2", "T3" = "t3", "T4" = "t4")

# Metadata (same as r2_simple_maaslin3.R)
grp <- c("1" = "U-H", "6" = "U-L", "3" = "IS-H", "2" = "IS-L", "4" = "RS-H", "5" = "RS-L")
meta <- readRDS(here("results", "metadata.withgrp.Apr15.RDS")) %>%
  ungroup() %>%
  filter(!is.na(status)) %>%
  transmute(library_id, subject_id = as.character(subject_id), side, age_g,
            timepoints = as.character(timepoints),
            stab_group = factor(grp[as.character(status)], levels = grp)) %>%
  column_to_rownames("library_id")

# Pathways: samples in rows
pw <- read.csv(here("data", "humann3_pathabundance_relab_community.csv"),
               check.names = FALSE, row.names = "tax")
pw <- pw[, rownames(meta)]
pw[is.na(pw)] <- 0
pw <- pw[rowSums(pw) > 0, ]
pw <- as.data.frame(t(pw))

# One MaAsLin3 run per time point
res <- map_dfr(names(tps), function(tp) {
  ids <- rownames(meta)[meta$timepoints == tp]
  od  <- file.path(out_dir, tps[[tp]])
  print(length(ids))
  maaslin3(
    input_data = pw[ids, ], input_metadata = meta[ids, ], output = od,
    formula = "~ stab_group + age_g + side + (1 | subject_id)",
    normalization = "TSS", transform = "LOG",
    min_prevalence = 0.1, max_significance = 0.05, correction = "BH",
    small_random_effects = TRUE,        # only 2 samples per person at a time point
    plot_summary_plot = FALSE, plot_associations = FALSE
  )
  read.delim(file.path(od, "all_results.tsv")) %>% mutate(timepoint = tp)
})
write.csv(res, file.path(out_dir, "all_timepoints_results.csv"), row.names = FALSE)

# Significant pathways per time point (any group vs U-H, abundance or prevalence)
sig <- res %>%
  filter(metadata == "stab_group", qval_joint <= 0.05, is.na(error)) %>%
  distinct(timepoint, feature)

# LEfSe hits (LDA > 3) per time point, with pathway names
id_map <- read.csv(here("scripts", "revision", "reviewer2_pathway_results", "pathway_id_map.csv"))
lefse <- map_dfr(names(tps), function(tp) {
  read.delim(here("lefse", "pathway_data_custom", paste0("mod_path_", tps[[tp]], ".res")),
             header = FALSE, col.names = c("id", "logmax", "class", "LDA", "p")) %>%
    mutate(LDA = suppressWarnings(as.numeric(LDA))) %>%
    filter(!is.na(LDA), LDA > 3) %>%
    transmute(timepoint = tp, feature = id_map$pathway[match(id, id_map$feature)])
})

# Overlap per time point
overlap <- map_dfr(names(tps), function(tp) {
  m <- unique(sig$feature[sig$timepoint == tp])
  l <- unique(lefse$feature[lefse$timepoint == tp])
  tibble(timepoint = tp, maaslin3 = length(m), lefse = length(l),
         shared = length(intersect(m, l)),
         maaslin3_only = length(setdiff(m, l)), lefse_only = length(setdiff(l, m)))
})
write.csv(overlap, file.path(out_dir, "overlap_with_lefse.csv"), row.names = FALSE)
overlap
