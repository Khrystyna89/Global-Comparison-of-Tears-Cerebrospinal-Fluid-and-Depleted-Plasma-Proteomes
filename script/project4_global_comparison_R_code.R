# ============================================================
# Project 4: Global comparison of Tears, CSF and Depleted Plasma DIA proteomes
# Author: for proteomics project workflow
# Purpose:
#   1) Count proteins in each dataset
#   2) Plot mean abundance vs detection count
#   3) Build UpSet plot for all three fluids
#   4) Build sample correlation heatmap
#   5) Build heatmap for proteins shared across all three fluids
#   6) Identify shared and fluid-specific proteins
#   7) Build rank-abundance curves
# ============================================================

# -----------------------------
# 0. Packages
# -----------------------------
# Install once if needed:
# install.packages(c("tidyverse", "pheatmap", "ComplexUpset", "openxlsx", "data.table", "R.utils"))

library(tidyverse)
library(data.table)
library(pheatmap)
library(ComplexUpset)
library(openxlsx)

# -----------------------------
# 1. User settings
# -----------------------------
# Put the ZIP files in the same folder as this R script, or change paths below.

tears_zip  <- "Tears_DIA(1).zip"
csf_zip    <- "CSF_DIA(1).zip"
plasma_zip <- "Depleted_plasma_DIA(1).zip"

out_dir <- "Project4_global_comparison_R_outputs"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

qvalue_cutoff <- 0.01

# -----------------------------
# 2. Helper functions
# -----------------------------

extract_zip_to_temp <- function(zip_file) {
  if (!file.exists(zip_file)) {
    stop(paste("File not found:", zip_file))
  }
  temp_dir <- tempfile(pattern = tools::file_path_sans_ext(basename(zip_file)))
  dir.create(temp_dir, recursive = TRUE)
  unzip(zip_file, exdir = temp_dir)
  return(temp_dir)
}

find_file <- function(folder, pattern) {
  files <- list.files(folder, recursive = TRUE, full.names = TRUE)
  matched <- files[str_detect(basename(files), regex(pattern, ignore_case = TRUE))]
  if (length(matched) == 0) {
    stop(paste("No file matching pattern found:", pattern, "in", folder))
  }
  return(matched[1])
}

# Convert first accession in semicolon-separated protein accessions into primary Protein_ID
clean_protein_id <- function(x) {
  x <- as.character(x)
  x <- str_split_fixed(x, ";", 2)[, 1]
  x <- str_trim(x)
  return(x)
}

# Read Tears protein-group matrix: wide format
read_tears_pg_matrix <- function(zip_file) {
  folder <- extract_zip_to_temp(zip_file)
  pg_file <- find_file(folder, "pg_matrix\\.tsv$")
  message("Reading Tears file: ", pg_file)
  df <- fread(pg_file, data.table = FALSE)
  
  # Expected DIA-NN pg_matrix columns may include Protein.Group, Protein.Names, Genes, etc.
  if (!"Protein.Group" %in% colnames(df)) {
    stop("Tears pg_matrix must contain 'Protein.Group'.")
  }
  
  meta_cols <- c("Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description",
                 "N.Sequences", "N.Proteotypic.Sequences", "Q.Value")
  sample_cols <- setdiff(colnames(df), intersect(meta_cols, colnames(df)))
  
  # Keep numeric sample columns only
  numeric_cols <- sample_cols[sapply(df[sample_cols], is.numeric)]
  
  out <- df %>%
    mutate(Protein_ID = clean_protein_id(Protein.Group)) %>%
    select(Protein_ID, any_of("Protein.Names"), any_of("Genes"), all_of(numeric_cols)) %>%
    group_by(Protein_ID) %>%
    summarise(
      Protein.Names = first(na.omit(Protein.Names)),
      Genes = first(na.omit(Genes)),
      across(all_of(numeric_cols), ~max(.x, na.rm = TRUE)),
      .groups = "drop"
    )
  
  # Replace -Inf from all-NA max with NA
  out[out == -Inf] <- NA
  return(out)
}

# Read CSF / plasma long-format DIA quant files and pivot to wide protein x sample matrix
read_long_quant_matrix <- function(zip_file, preferred_pattern, fluid_name, qvalue_cutoff = 0.01) {
  folder <- extract_zip_to_temp(zip_file)
  
  # Some archives contain nested ZIPs. Extract nested ZIPs too.
  nested_zips <- list.files(folder, recursive = TRUE, full.names = TRUE, pattern = "\\.zip$")
  if (length(nested_zips) > 0) {
    for (z in nested_zips) {
      unzip(z, exdir = dirname(z))
    }
  }
  
  quant_file <- find_file(folder, preferred_pattern)
  message("Reading ", fluid_name, " file: ", quant_file)
  df <- fread(quant_file, data.table = FALSE)
  
  required_cols <- c("PG.ProteinAccessions", "PG.Quantity")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(paste("Missing required columns in", fluid_name, ":", paste(missing_cols, collapse = ", ")))
  }
  
  # Define sample column
  if ("R.FileName" %in% colnames(df)) {
    df$Sample <- df$R.FileName
  } else if ("R.Condition" %in% colnames(df) && "R.Replicate" %in% colnames(df)) {
    df$Sample <- paste(df$R.Condition, df$R.Replicate, sep = "_")
  } else {
    stop(paste("Could not identify sample columns for", fluid_name))
  }
  
  # Optional q-value filtering
  if ("PG.Qvalue" %in% colnames(df)) {
    df <- df %>% filter(is.na(PG.Qvalue) | PG.Qvalue <= qvalue_cutoff)
  }
  
  # Optional annotation columns
  if (!"PG.ProteinNames" %in% colnames(df)) df$PG.ProteinNames <- NA_character_
  if (!"PG.Genes" %in% colnames(df)) df$PG.Genes <- NA_character_
  if (!"PG.ProteinDescriptions" %in% colnames(df)) df$PG.ProteinDescriptions <- NA_character_
  
  wide <- df %>%
    mutate(
      Protein_ID = clean_protein_id(PG.ProteinAccessions),
      Quantity = as.numeric(PG.Quantity)
    ) %>%
    filter(!is.na(Protein_ID), Protein_ID != "") %>%
    group_by(Protein_ID, Sample) %>%
    summarise(Abundance = max(Quantity, na.rm = TRUE), .groups = "drop") %>%
    mutate(Abundance = ifelse(is.infinite(Abundance), NA, Abundance)) %>%
    pivot_wider(names_from = Sample, values_from = Abundance)
  
  annotations <- df %>%
    mutate(Protein_ID = clean_protein_id(PG.ProteinAccessions)) %>%
    group_by(Protein_ID) %>%
    summarise(
      Protein.Names = first(na.omit(PG.ProteinNames)),
      Genes = first(na.omit(PG.Genes)),
      Protein.Description = first(na.omit(PG.ProteinDescriptions)),
      .groups = "drop"
    )
  
  out <- wide %>% left_join(annotations, by = "Protein_ID") %>%
    relocate(Protein_ID, Protein.Names, Genes, Protein.Description)
  
  return(out)
}

get_sample_cols <- function(df) {
  meta_cols <- c("Protein_ID", "Protein.Names", "Genes", "Protein.Description")
  sample_cols <- setdiff(colnames(df), intersect(meta_cols, colnames(df)))
  sample_cols <- sample_cols[sapply(df[sample_cols], is.numeric)]
  return(sample_cols)
}

matrix_to_long <- function(df, fluid_name) {
  sample_cols <- get_sample_cols(df)
  df %>%
    select(Protein_ID, all_of(sample_cols)) %>%
    pivot_longer(cols = all_of(sample_cols), names_to = "Sample", values_to = "Abundance") %>%
    mutate(Fluid = fluid_name)
}

calculate_detection_stats <- function(df, fluid_name) {
  sample_cols <- get_sample_cols(df)
  df %>%
    rowwise() %>%
    mutate(
      Mean_abundance = mean(c_across(all_of(sample_cols)), na.rm = TRUE),
      Detection_count = sum(!is.na(c_across(all_of(sample_cols))) & c_across(all_of(sample_cols)) > 0),
      Detection_frequency = Detection_count / length(sample_cols)
    ) %>%
    ungroup() %>%
    mutate(Mean_abundance = ifelse(is.nan(Mean_abundance), NA, Mean_abundance),
           Fluid = fluid_name) %>%
    select(Protein_ID, Fluid, Mean_abundance, Detection_count, Detection_frequency)
}

# -----------------------------
# 3. Read and harmonize datasets
# -----------------------------

tears  <- read_tears_pg_matrix(tears_zip)
csf    <- read_long_quant_matrix(csf_zip, "CSF_DIA_Quant\\.tsv$", "CSF", qvalue_cutoff)
plasma <- read_long_quant_matrix(plasma_zip, "Depleted.*quant.*\\.tsv$|Depleted_plasma.*\\.tsv$|plasma.*quant.*\\.tsv$", "Depleted plasma", qvalue_cutoff)

write.csv(tears,  file.path(out_dir, "Tears_protein_matrix.csv"), row.names = FALSE)
write.csv(csf,    file.path(out_dir, "CSF_protein_matrix.csv"), row.names = FALSE)
write.csv(plasma, file.path(out_dir, "Depleted_plasma_protein_matrix.csv"), row.names = FALSE)

# -----------------------------
# 4. Protein counts / protein coverage
# -----------------------------

tears_proteins  <- unique(tears$Protein_ID)
csf_proteins    <- unique(csf$Protein_ID)
plasma_proteins <- unique(plasma$Protein_ID)
all_proteins <- unique(c(tears_proteins, csf_proteins, plasma_proteins))

protein_counts <- tibble(
  Fluid = c("Tears", "CSF", "Depleted plasma"),
  Protein_count = c(length(tears_proteins), length(csf_proteins), length(plasma_proteins)),
  Sample_count = c(length(get_sample_cols(tears)), length(get_sample_cols(csf)), length(get_sample_cols(plasma)))
)

write.csv(protein_counts, file.path(out_dir, "protein_counts.csv"), row.names = FALSE)

png(file.path(out_dir, "01_protein_coverage_barplot.png"), width = 1800, height = 1200, res = 200)
ggplot(protein_counts, aes(x = Fluid, y = Protein_count)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = Protein_count), vjust = -0.4, size = 4) +
  theme_minimal(base_size = 14) +
  labs(title = "Protein coverage across biological fluids",
       x = "Biological fluid", y = "Number of detected proteins")
dev.off()

# -----------------------------
# 5. Mean abundance vs detection count
# -----------------------------

tears_stats  <- calculate_detection_stats(tears, "Tears")
csf_stats    <- calculate_detection_stats(csf, "CSF")
plasma_stats <- calculate_detection_stats(plasma, "Depleted plasma")
all_stats <- bind_rows(tears_stats, csf_stats, plasma_stats)

write.csv(all_stats, file.path(out_dir, "protein_detection_mean_abundance_stats.csv"), row.names = FALSE)

png(file.path(out_dir, "02_mean_abundance_vs_detection_count.png"), width = 2200, height = 1300, res = 200)
ggplot(all_stats, aes(x = log10(Mean_abundance + 1), y = Detection_count)) +
  geom_point(alpha = 0.45, size = 1.1) +
  facet_wrap(~Fluid, scales = "free") +
  theme_minimal(base_size = 14) +
  labs(title = "Mean protein abundance vs detection frequency",
       x = "log10(mean abundance + 1)",
       y = "Number of samples with detected protein")
dev.off()

# -----------------------------
# 6. UpSet plot and intersections
# -----------------------------

upset_df <- tibble(
  Protein_ID = all_proteins,
  Tears = Protein_ID %in% tears_proteins,
  CSF = Protein_ID %in% csf_proteins,
  Depleted_plasma = Protein_ID %in% plasma_proteins
)

write.csv(upset_df, file.path(out_dir, "upset_membership_table.csv"), row.names = FALSE)

intersection_summary <- upset_df %>%
  mutate(Intersection = case_when(
    Tears & CSF & Depleted_plasma ~ "Tears ∩ CSF ∩ Depleted plasma",
    Tears & CSF & !Depleted_plasma ~ "Tears ∩ CSF only",
    Tears & !CSF & Depleted_plasma ~ "Tears ∩ Depleted plasma only",
    !Tears & CSF & Depleted_plasma ~ "CSF ∩ Depleted plasma only",
    Tears & !CSF & !Depleted_plasma ~ "Tears only",
    !Tears & CSF & !Depleted_plasma ~ "CSF only",
    !Tears & !CSF & Depleted_plasma ~ "Depleted plasma only",
    TRUE ~ "None"
  )) %>%
  count(Intersection, name = "Protein_count") %>%
  arrange(desc(Protein_count))

write.csv(intersection_summary, file.path(out_dir, "upset_intersections.csv"), row.names = FALSE)

png(file.path(out_dir, "03_upset_plot.png"), width = 1800, height = 1200, res = 200)
print(
  upset(
    upset_df,
    intersect = c("Tears", "CSF", "Depleted_plasma"),
    name = "Protein intersections",
    width_ratio = 0.2
  ) + theme_minimal(base_size = 12)
)
dev.off()

# -----------------------------
# 7. Shared and fluid-specific proteins
# -----------------------------

shared_all <- upset_df %>% filter(Tears, CSF, Depleted_plasma) %>% pull(Protein_ID)
tears_specific  <- upset_df %>% filter(Tears, !CSF, !Depleted_plasma) %>% pull(Protein_ID)
csf_specific    <- upset_df %>% filter(!Tears, CSF, !Depleted_plasma) %>% pull(Protein_ID)
plasma_specific <- upset_df %>% filter(!Tears, !CSF, Depleted_plasma) %>% pull(Protein_ID)

write.csv(tibble(Protein_ID = shared_all), file.path(out_dir, "shared_proteins_all_three_fluids.csv"), row.names = FALSE)
write.csv(tibble(Protein_ID = tears_specific), file.path(out_dir, "tears_specific_proteins.csv"), row.names = FALSE)
write.csv(tibble(Protein_ID = csf_specific), file.path(out_dir, "csf_specific_proteins.csv"), row.names = FALSE)
write.csv(tibble(Protein_ID = plasma_specific), file.path(out_dir, "depleted_plasma_specific_proteins.csv"), row.names = FALSE)

# -----------------------------
# 8. Combined abundance matrix and sample correlation heatmap
# -----------------------------

all_long <- bind_rows(
  matrix_to_long(tears, "Tears"),
  matrix_to_long(csf, "CSF"),
  matrix_to_long(plasma, "Depleted_plasma")
) %>%
  mutate(Sample_ID = paste(Fluid, Sample, sep = "_"))

combined_matrix <- all_long %>%
  select(Protein_ID, Sample_ID, Abundance) %>%
  group_by(Protein_ID, Sample_ID) %>%
  summarise(Abundance = max(Abundance, na.rm = TRUE), .groups = "drop") %>%
  mutate(Abundance = ifelse(is.infinite(Abundance), NA, Abundance)) %>%
  pivot_wider(names_from = Sample_ID, values_from = Abundance)

combined_mat <- combined_matrix %>% column_to_rownames("Protein_ID") %>% as.matrix()

# Optional log transform for correlation if raw intensities are strongly skewed
combined_mat_log <- log10(combined_mat + 1)

cor_matrix <- cor(combined_mat_log, use = "pairwise.complete.obs", method = "pearson")
write.csv(cor_matrix, file.path(out_dir, "sample_correlation_matrix.csv"))

png(file.path(out_dir, "04_sample_correlation_heatmap.png"), width = 2200, height = 2000, res = 200)
pheatmap(
  cor_matrix,
  main = "Sample correlation heatmap",
  fontsize = 6,
  show_rownames = FALSE,
  show_colnames = FALSE
)
dev.off()

# -----------------------------
# 9. Heatmap for shared proteins across all three fluids
# -----------------------------

shared_mat <- combined_mat_log[rownames(combined_mat_log) %in% shared_all, , drop = FALSE]

# Keep proteins observed in at least a few samples
shared_mat <- shared_mat[rowSums(!is.na(shared_mat)) >= 3, , drop = FALSE]

# Row-mean imputation only for visualization
row_mean_impute <- function(mat) {
  for (i in seq_len(nrow(mat))) {
    m <- mean(mat[i, ], na.rm = TRUE)
    mat[i, is.na(mat[i, ])] <- m
  }
  return(mat)
}

shared_mat_imp <- row_mean_impute(shared_mat)
shared_scaled <- t(scale(t(shared_mat_imp)))
shared_scaled <- shared_scaled[complete.cases(shared_scaled), , drop = FALSE]

# Use top 100 most variable shared proteins if there are many
if (nrow(shared_scaled) > 100) {
  vars <- apply(shared_scaled, 1, var, na.rm = TRUE)
  top_ids <- names(sort(vars, decreasing = TRUE))[1:100]
  shared_scaled_plot <- shared_scaled[top_ids, , drop = FALSE]
} else {
  shared_scaled_plot <- shared_scaled
}

png(file.path(out_dir, "05_shared_proteins_heatmap_top_variable.png"), width = 2300, height = 1900, res = 200)
pheatmap(
  shared_scaled_plot,
  main = "Shared proteins across Tears, CSF and Depleted plasma",
  show_rownames = TRUE,
  show_colnames = FALSE,
  fontsize_row = 5,
  fontsize_col = 5
)
dev.off()

# -----------------------------
# 10. Rank-abundance curves and dynamic range
# -----------------------------

rank_abundance <- all_stats %>%
  filter(!is.na(Mean_abundance), Mean_abundance > 0) %>%
  group_by(Fluid) %>%
  arrange(desc(Mean_abundance), .by_group = TRUE) %>%
  mutate(Rank = row_number()) %>%
  ungroup()

write.csv(rank_abundance, file.path(out_dir, "rank_abundance_values.csv"), row.names = FALSE)

png(file.path(out_dir, "06_rank_abundance_curves.png"), width = 1900, height = 1300, res = 200)
ggplot(rank_abundance, aes(x = Rank, y = Mean_abundance, color = Fluid)) +
  geom_line(linewidth = 0.9) +
  scale_y_log10() +
  theme_minimal(base_size = 14) +
  labs(title = "Rank-abundance curves across biological fluids",
       x = "Protein rank",
       y = "Mean abundance, log10 scale")
dev.off()

dynamic_range <- all_stats %>%
  filter(!is.na(Mean_abundance), Mean_abundance > 0) %>%
  group_by(Fluid) %>%
  summarise(
    Max_mean_abundance = max(Mean_abundance, na.rm = TRUE),
    Min_mean_abundance = min(Mean_abundance, na.rm = TRUE),
    Dynamic_range_log10 = log10(Max_mean_abundance / Min_mean_abundance),
    .groups = "drop"
  )

write.csv(dynamic_range, file.path(out_dir, "dynamic_range_summary.csv"), row.names = FALSE)

# -----------------------------
# 11. Stable shared proteins
# -----------------------------

shared_stability <- all_long %>%
  filter(Protein_ID %in% shared_all) %>%
  group_by(Protein_ID, Fluid) %>%
  summarise(
    Mean_abundance = mean(Abundance, na.rm = TRUE),
    Detection_frequency = mean(!is.na(Abundance) & Abundance > 0),
    CV = sd(Abundance, na.rm = TRUE) / mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    CV = ifelse(is.nan(CV) | is.infinite(CV), NA, CV)
  )

stable_shared <- shared_stability %>%
  filter(Detection_frequency >= 0.70) %>%
  group_by(Protein_ID) %>%
  filter(n_distinct(Fluid) == 3) %>%
  ungroup()

write.csv(shared_stability, file.path(out_dir, "shared_proteins_detection_CV.csv"), row.names = FALSE)
write.csv(stable_shared, file.path(out_dir, "stable_shared_proteins_detection_CV.csv"), row.names = FALSE)

# -----------------------------
# 12. Summary table and Excel report
# -----------------------------

summary_table <- tibble(
  Metric = c(
    "Total proteins in Tears",
    "Total proteins in CSF",
    "Total proteins in Depleted plasma",
    "Number of Tears samples",
    "Number of CSF samples",
    "Number of Depleted plasma samples",
    "Shared proteins across all three fluids",
    "Tears-specific proteins",
    "CSF-specific proteins",
    "Depleted plasma-specific proteins",
    "Stable shared proteins, detection frequency >= 70% in each fluid"
  ),
  Value = c(
    length(tears_proteins),
    length(csf_proteins),
    length(plasma_proteins),
    length(get_sample_cols(tears)),
    length(get_sample_cols(csf)),
    length(get_sample_cols(plasma)),
    length(shared_all),
    length(tears_specific),
    length(csf_specific),
    length(plasma_specific),
    length(unique(stable_shared$Protein_ID))
  )
)

write.csv(summary_table, file.path(out_dir, "global_comparison_summary.csv"), row.names = FALSE)

wb <- createWorkbook()
addWorksheet(wb, "Summary")
writeData(wb, "Summary", summary_table)
addWorksheet(wb, "Protein counts")
writeData(wb, "Protein counts", protein_counts)
addWorksheet(wb, "Dynamic range")
writeData(wb, "Dynamic range", dynamic_range)
addWorksheet(wb, "Intersections")
writeData(wb, "Intersections", intersection_summary)
addWorksheet(wb, "Shared all three")
writeData(wb, "Shared all three", tibble(Protein_ID = shared_all))
addWorksheet(wb, "Stable shared")
writeData(wb, "Stable shared", stable_shared)
addWorksheet(wb, "Tears specific")
writeData(wb, "Tears specific", tibble(Protein_ID = tears_specific))
addWorksheet(wb, "CSF specific")
writeData(wb, "CSF specific", tibble(Protein_ID = csf_specific))
addWorksheet(wb, "Plasma specific")
writeData(wb, "Plasma specific", tibble(Protein_ID = plasma_specific))

saveWorkbook(wb, file.path(out_dir, "Project4_global_comparison_R_results.xlsx"), overwrite = TRUE)

message("Analysis completed successfully.")
message("Results saved to: ", normalizePath(out_dir))

# -----------------------------
# 13. Console interpretation helper
# -----------------------------

cat("\n================ PROJECT 4 SUMMARY ================\n")
print(summary_table)
cat("\nProtein coverage:\n")
print(protein_counts)
cat("\nDynamic range:\n")
print(dynamic_range)
cat("\nMain interpretation:\n")
cat("- The fluid with the highest protein coverage is: ", protein_counts$Fluid[which.max(protein_counts$Protein_count)], "\n", sep = "")
cat("- The fluid with the widest dynamic range is: ", dynamic_range$Fluid[which.max(dynamic_range$Dynamic_range_log10)], "\n", sep = "")
cat("- Shared proteins across all three fluids: ", length(shared_all), "\n", sep = "")
cat("- Stable shared proteins with detection frequency >= 70% in each fluid: ", length(unique(stable_shared$Protein_ID)), "\n", sep = "")
cat("===================================================\n")
