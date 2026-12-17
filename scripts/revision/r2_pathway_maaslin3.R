# r2_pathway_maaslin3.R ---------------------------------------------------------
# Reviewer 2: the LEfSe/LDA pathway comparison (Figure 4D, Supp. Fig. 14) does not
# account for repeated measures (the two body sites of a subject are sampled at every
# time point). Here the same HUMAnN3 community-level pathway table is re-tested with
# MaAsLin3 (linear mixed models, random intercept for subject), and compared with the
# original LEfSe hits (LDA > 3).
#
#   Model A  all 432 libraries together
#            ~ group(stab_group) + timepoints + age_g + side
#              + (1 | subject_id) + (1 | series)
#            series = subject x site: the six time points of one site are repeated
#            measures, and the stability group is assigned per site series.
#            (The first run, Dec 2026, had (1 | subject_id) only; its results are kept
#            in modelA_group_effect.csv for comparison.)
#   Model B  one model per time point (mirrors the LEfSe design)
#            ~ group(stab_group) + age_g + side + (1 | subject_id)
#   Sequencing depth is not a covariate. TRANSFORM = "LOG" (MaAsLin3 default) or "NONE";
#   outputs go to reviewer2_pathway_results_<TRANSFORM>_nodepth/.
#
# stab_group is tested with MaAsLin3's omnibus group() term (joint q-value across the
# six stability groups). Nothing existing is modified: inputs are read from data/,
# results/ and lefse/; outputs go to scripts/revision/reviewer2_pathway_results/.
# Run from the project root. Needs the Bioconductor package maaslin3.
# ------------------------------------------------------------------------------
# TRANSFORM can be set before sourcing (see r2b_compare_transforms.R); default LOG
keep <- intersect(ls(), c("TRANSFORM", "OUT_SUFFIX"))
rm(list = setdiff(ls(), keep)); rm(keep)
if (!exists("TRANSFORM")) TRANSFORM <- "LOG"
stopifnot(TRANSFORM %in% c("LOG", "NONE"))

pkgs <- c("tidyverse", "here")
for (p in pkgs) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
if (!requireNamespace("maaslin3", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
  BiocManager::install("maaslin3")
}
suppressPackageStartupMessages({ library(tidyverse); library(here); library(maaslin3) })
select <- dplyr::select; filter <- dplyr::filter

set.seed(100)
Q_CUT    <- 0.05    # FDR threshold for the joint group test
MIN_PREV <- 0.10    # pathway must be non-zero in >= 10% of the libraries analysed
# One folder per transform; the first run (LOG + log10 reads covariate) stays in
# reviewer2_pathway_results/ for comparison
out_dir  <- here("scripts", "revision", paste0("reviewer2_pathway_results_", TRANSFORM, "_nodepth"))
message("Transform: ", TRANSFORM, " | output: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Metadata: stability group of every library (as in figure4.Rmd) -------------
load(here("data", "metadata_final.Rdata"))          # metadata_all_final
metadata_all_final <- metadata_all_final %>% ungroup()
required_labels <- readRDS(here("results", "metadata.withgrp.Apr15.RDS")) %>% ungroup()

group_levels    <- c("U-H", "U-L", "IS-H", "IS-L", "RS-H", "RS-L")
status_to_group <- c("1" = "U-H", "6" = "U-L", "3" = "IS-H", "2" = "IS-L", "4" = "RS-H", "5" = "RS-L")
tp_levels       <- c("T0-Pre", "T0-Post", "T1", "T2", "T3", "T4")
timepoint_files <- c("T0-Pre" = "t0_pre", "T0-Post" = "t0_post", "T1" = "t1",
                     "T2" = "t2", "T3" = "t3", "T4" = "t4")

# Sequencing depth is a covariate (MaAsLin3 prevalence models are depth-sensitive)
reads_col <- intersect(c("microbial_reads", "total_reads"), names(metadata_all_final))[1]
message("Depth covariate: ", ifelse(is.na(reads_col), "none found (column not in metadata_all_final)", reads_col))

meta <- required_labels %>%
  filter(!is.na(status)) %>%
  transmute(library_id, subject_id = as.character(subject_id), side = factor(side),
            age_g = factor(age_g),
            timepoints = factor(timepoints, levels = tp_levels),
            stab_group = factor(status_to_group[as.character(status)], levels = group_levels),
            series = paste(subject_id, side, sep = "_"))
if (!is.na(reads_col)) {
  meta <- meta %>% left_join(metadata_all_final %>% select(library_id, reads = all_of(reads_col)), by = "library_id") %>%
    mutate(log_reads = log10(as.numeric(reads))) %>% select(-reads)
}
stopifnot(nrow(meta) == 432, !anyNA(meta$stab_group))   # 432 libraries, blanks excluded

# ---- Pathway table: same filtering and Pwy IDs as figure4.Rmd -------------------
pw <- read.csv(here("data", "humann3_pathabundance_relab_community.csv"),
               check.names = FALSE, colClasses = "character") %>% column_to_rownames("tax")
pw <- pw %>% select(any_of(meta$library_id)) %>% select(where(~ !all(is.na(.))))
pw[is.na(pw)] <- 0
pw <- pw %>% mutate(across(everything(), as.numeric))
pw <- pw[rowSums(pw) != 0, ]
pw <- pw[, colSums(pw) != 0]
pw_names <- tibble(feature = paste0("Pwy", seq_len(nrow(pw))), pathway = rownames(pw))  # LEfSe-compatible IDs
write.csv(pw_names, file.path(out_dir, "pathway_id_map.csv"), row.names = FALSE)

abund <- pw; rownames(abund) <- pw_names$feature
abund <- as.data.frame(t(abund))                    # samples in rows, pathways in columns
meta  <- meta %>% filter(library_id %in% rownames(abund))
abund <- abund[meta$library_id, , drop = FALSE]
meta_df <- meta %>% column_to_rownames("library_id")
stopifnot(identical(rownames(abund), rownames(meta_df)))
message(nrow(abund), " libraries x ", ncol(abund), " pathways")

# Sequencing depth is not a covariate (Dec 2026)
depth_term <- ""

run_maaslin3 <- function(ab, md, outdir, formula, small_re = FALSE) {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  maaslin3(
    input_data = ab, input_metadata = md, output = outdir, formula = formula,
    normalization = "TSS", transform = TRANSFORM, augment = TRUE, standardize = TRUE,
    warn_prevalence = (TRANSFORM == "LOG"),   # MaAsLin3 only allows this check with LOG
    max_significance = Q_CUT, correction = "BH",
    min_prevalence = MIN_PREV, small_random_effects = small_re,
    plot_summary_plot = FALSE, plot_associations = FALSE, verbosity = "WARN"
  )
  read.delim(file.path(outdir, "all_results.tsv"), check.names = FALSE)
}

# Joint (omnibus) q-value of the stability-group term, one row per pathway
group_q <- function(res) {
  g <- res %>% filter(grepl("stab_group", metadata))
  if (nrow(g) == 0) stop("No stab_group rows in all_results.tsv; check unique(res$metadata): ",
                         paste(unique(res$metadata), collapse = ", "))
  g %>% mutate(q = dplyr::coalesce(qval_joint, qval_individual)) %>%
    group_by(feature, model) %>% summarise(q = suppressWarnings(min(q, na.rm = TRUE)), .groups = "drop") %>%
    mutate(q = ifelse(is.infinite(q), NA_real_, q))
}

# ---- Model A: all time points, subject random effect ----------------------------
fmA <- paste0("~ group(stab_group) + timepoints + age_g + side", depth_term,
              " + (1 | subject_id) + (1 | series)")
resA <- run_maaslin3(abund, meta_df, file.path(out_dir, "modelA_series_all_timepoints"), fmA)
qA <- group_q(resA) %>% left_join(pw_names, by = "feature") %>% arrange(q)
write.csv(qA, file.path(out_dir, "modelA_series_group_effect.csv"), row.names = FALSE)

# Comparison with the first Model A run (subject random effect only), if present
oldA_file <- file.path(out_dir, "modelA_group_effect.csv")
if (file.exists(oldA_file)) {
  sig_old <- read.csv(oldA_file) %>% filter(!is.na(q), q <= Q_CUT) %>% distinct(feature) %>% pull(feature)
  sig_new <- qA %>% filter(!is.na(q), q <= Q_CUT) %>% distinct(feature) %>% pull(feature)
  cmpA <- tibble(subject_only = length(sig_old), subject_plus_series = length(sig_new),
                 shared = length(intersect(sig_old, sig_new)),
                 only_subject_only = length(setdiff(sig_old, sig_new)),
                 only_subject_plus_series = length(setdiff(sig_new, sig_old)))
  print(cmpA)
  write.csv(cmpA, file.path(out_dir, "modelA_random_effect_comparison.csv"), row.names = FALSE)
}
message("Model A: ", qA %>% filter(!is.na(q), q <= Q_CUT) %>% distinct(feature) %>% nrow(), " pathways with a stability-group effect (q <= ", Q_CUT, ")")

# ---- Model B: per time point (same design as the LEfSe analysis) -----------------
# Model B is unchanged (each subject has two samples per time point, so the subject
# random effect is sufficient). Saved results are reused; delete the csv to refit.
fmB <- paste0("~ group(stab_group) + age_g + side", depth_term, " + (1 | subject_id)")
resB_file <- file.path(out_dir, "modelB_group_effect_by_timepoint.csv")
if (file.exists(resB_file)) {
  resB <- read.csv(resB_file)
  message("Model B: reusing ", resB_file)
} else resB <- map_dfr(tp_levels, function(tp) {
  ids <- rownames(meta_df)[meta_df$timepoints == tp]
  r <- run_maaslin3(abund[ids, , drop = FALSE], meta_df[ids, , drop = FALSE],
                    file.path(out_dir, paste0("modelB_", timepoint_files[[tp]])), fmB, small_re = TRUE)
  group_q(r) %>% mutate(timepoint = tp)
}) %>% left_join(pw_names, by = "feature")
write.csv(resB, file.path(out_dir, "modelB_group_effect_by_timepoint.csv"), row.names = FALSE)

# ---- Original LEfSe hits (LDA > 3) -------------------------------------------------
read_lefse <- function(tp) {
  read.delim(here("lefse", "pathway_data_custom", paste0("mod_path_", timepoint_files[[tp]], ".res")),
             header = FALSE, col.names = c("feature", "logmax", "class", "LDA", "p"),
             na.strings = c("", "NA"), stringsAsFactors = FALSE) %>%
    mutate(LDA = suppressWarnings(as.numeric(LDA))) %>%
    filter(!is.na(LDA), LDA > 3) %>% transmute(feature, timepoint = tp, lefse_class = class, LDA)
}
lefse <- map_dfr(tp_levels, read_lefse)

# ---- Overlap per time point ---------------------------------------------------------
sigB <- resB %>% filter(!is.na(q), q <= Q_CUT) %>% distinct(feature, timepoint)   # abundance + prevalence rows collapsed
overlap <- map_dfr(tp_levels, function(tp) {
  # unique(): abundance and prevalence rows of a pathway must count once
  l <- unique(lefse$feature[lefse$timepoint == tp]); m <- unique(sigB$feature[sigB$timepoint == tp])
  tibble(timepoint = tp, lefse_LDA3 = length(l), maaslin3_q05 = length(m),
         shared = length(intersect(l, m)), lefse_only = length(setdiff(l, m)), maaslin3_only = length(setdiff(m, l)))
})
print(overlap)
write.csv(overlap, file.path(out_dir, "overlap_lefse_vs_maaslin3.csv"), row.names = FALSE)

# Pathway-level table for Supplementary Data File 5 style output
full <- resB %>% full_join(lefse, by = c("feature", "timepoint")) %>%
  mutate(sig_maaslin3 = !is.na(q) & q <= Q_CUT, sig_lefse = !is.na(LDA)) %>%
  arrange(timepoint, q)
write.csv(full, file.path(out_dir, "pathway_results_by_timepoint.csv"), row.names = FALSE)

# Mean relative abundance per group and time point: direction of the effects
means <- abund %>% rownames_to_column("library_id") %>%
  left_join(meta %>% select(library_id, stab_group, timepoints), by = "library_id") %>%
  pivot_longer(starts_with("Pwy"), names_to = "feature", values_to = "relab") %>%
  group_by(feature, timepoints, stab_group) %>% summarise(mean_relab = mean(relab), .groups = "drop")
write.csv(means, file.path(out_dir, "mean_relab_by_group_timepoint.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
message("Done. Results in ", out_dir)
