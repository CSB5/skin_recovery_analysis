rm(list=ls())

pacman::p_load(tidyverse, here)

species_map <- read_tsv(here('data','genus_species_uniq.tsv'))
#load(file = here::here('data','taxa_filtered_4124.RData'))
load(file = here::here('data','taxa_lvmh_all.RData'))


tax <- tax.s.profile.bracken.fil.renorm %>% rownames_to_column('Orgs') %>% 
  mutate(Species_name=paste0('s__', Orgs)) %>% 
  select(-Orgs) %>% 
  left_join(species_map) 
tax$Species_name[is.na(tax$Genus_name)]

# For 3 entries it is NA
which(is.na(tax$Genus_name))  
#f__Myoviridae|s__Vibrio_phage_ValB1MD-2
#f__Papillomaviridae|"s__Molossus_molossus_papillomavirus_1"
#f__Papillomaviridae|s__Human_papillomavirus_type_203
tax[833,]
tax[is.na(tax$Genus_name), 'Species_name']

tax <- tax %>%
  mutate(Genus_name = case_when(
    grepl('s__Vibrio_phage_ValB1MD-2', Species_name) ~ 'f__Myoviridae',
    grepl('s__Molossus_molossus_papillomavirus_1', Species_name) ~ 'f__Papillomaviridae',
    grepl('s__Human_papillomavirus_type_203', Species_name) ~ 'f__Papillomaviridae',
    TRUE ~ Genus_name  # keep original if no match
  ))
tax$Species_name[is.na(tax$Genus_name)]

chocophlan <- read.table(here('data','chocophlan_orgs.txt'))
which(!grepl('centroids', chocophlan$V1))
chocophlan_clean <- chocophlan %>%
  mutate(
    Genus_name_1 = str_extract(V1, "g__[^\\.]+"),
    Species_name = str_extract(V1, "s__[^\\.]+")
  )


tax_withchoc <- tax %>% left_join(chocophlan_clean, by='Species_name')

which(is.na(tax_withchoc$Genus_name_1))  

tax_withchoc[is.na(tax_withchoc$Genus_name_1), 'Species_name']

# Leaving out the NA columns
tax_withchoc_nona <- tax_withchoc %>% filter(!is.na(Genus_name_1)) %>% 
  select(-V1, -Genus_name_1) %>% 
  select(Species_name, Genus_name, everything()) %>% 
  mutate(for_metaphlan=paste0(Genus_name, '|', Species_name)) %>% 
  select(for_metaphlan, everything()) %>% 
  select(-Species_name, -Genus_name)

dir.create(here("data","humann2_input_files"), recursive = TRUE, showWarnings = FALSE)


for (i in 2:ncol(tax_withchoc_nona)) {
  out_df <- tax_withchoc_nona[, c(1, i)]
  out_file <- paste0("data/humann2_input_files/", colnames(tax_withchoc_nona)[i], "_humann.tsv")
  write.table(out_df, file = out_file, sep = "\t", col.names = FALSE, row.names = FALSE, quote = FALSE)
}

for (colname in colnames(tax_withchoc_nona)[-1]) {
  # Subset dataframe: first column + current column
  out_tax_withchoc_nona <- tax_withchoc_nona[, c(1, colname)]
  
  # Construct output filename
  out_file <- paste0("data/humann2_input_files/", colname, "_humann.tsv")
  
  # Write TSV without headers and row names
  write.table(out_tax_withchoc_nona, file = out_file, sep = "\t", col.names = FALSE, row.names = FALSE, quote = FALSE)
}

