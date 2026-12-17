# r2_simple_maaslin3.R -- MaAsLin3 on HUMAnN3 pathways, stability groups,
# accounting for repeated measurements (same person, same site over time).
library(tidyverse); library(here); library(maaslin3)

# Metadata: one row per library (432 skin samples)
grp <- c("1" = "U-H", "6" = "U-L", "3" = "IS-H", "2" = "IS-L", "4" = "RS-H", "5" = "RS-L")
meta <- readRDS(here("results", "metadata.withgrp.Apr15.RDS")) %>%
  ungroup() %>%
  filter(!is.na(status)) %>%
  transmute(library_id,
            subject_id = as.character(subject_id),
            series     = paste(subject_id, side, sep = "_"),   # one site of one person
            side, age_g,
            timepoints = factor(timepoints, levels = c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")),
            stab_group = factor(grp[as.character(status)], levels = grp)) %>%
  column_to_rownames("library_id")

# Pathways: rows = pathways, columns = libraries -> samples in rows
pw <- read.csv(here("data", "humann3_pathabundance_relab_community.csv"),
               check.names = FALSE, row.names = "tax")
pw <- pw[, rownames(meta)]
pw[is.na(pw)] <- 0
pw <- pw[rowSums(pw) > 0, ]
pw <- as.data.frame(t(pw))

# Model: random intercepts for person and for site within person
fit <- maaslin3(
  input_data     = pw,
  input_metadata = meta,
  output         = here("scripts", "revision", "maaslin3_pathways_simple"),
  formula        = "~ stab_group + timepoints + age_g + side + (1 | subject_id) + (1 | series)",
  normalization  = "TSS",
  transform      = "LOG",      # MaAsLin3 default; "NONE" gives singular fits for most pathways
  min_prevalence = 0.1,
  max_significance = 0.05,
  correction     = "BH"
)

# Pathways with a stability-group effect
res <- read.delim(here("scripts", "revision", "maaslin3_pathways_simple", "all_results.tsv"))
sig <- res %>% filter(grepl("stab_group", metadata), qval_joint <= 0.05) %>% distinct(feature)
nrow(sig)
