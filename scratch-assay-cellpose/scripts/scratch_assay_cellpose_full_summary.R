# ============================================================
# Scratch Assay Cellpose result aggregation and summarization
# scratch_assay_cellpose_full_summary.R
# ============================================================
#
# This script collects Cellpose analysis results from all
# results.csv files in the current experiment directory,
# applies slice-level QC decisions, and generates combined
# and slice-level summary CSV files.
#
# The current working directory is treated as the experiment
# result directory.
#
# Main outputs:
#   - ScratchAssay_Cellpose_all_results.csv
#   - ScratchAssay_healing_ratio_slice_level.csv
#
# Notes:
#   - QC is applied at the slice level.
#   - Missing healing_ratio values are replaced with 0.
#
# For detailed usage and directory structure, see MANUAL.md.
# ============================================================

library(tidyverse)

# ------------------------------------------------------------
# Experiment directory
# ------------------------------------------------------------
RUN_DIR <- getwd()
RUN_NAME <- basename(RUN_DIR)  # ログ用に残すだけ

ANALYSIS_ROOT <- RUN_DIR

# 出力 CSV（すべて RUN_DIR フォルダへ）
csv_all       <- file.path(RUN_DIR, "ScratchAssay_Cellpose_all_results.csv")
csv_slice     <- file.path(RUN_DIR, "ScratchAssay_healing_ratio_slice_level.csv")

# ------------------------------------------------------------
# 1. Collect results.csv files
# ------------------------------------------------------------
csv_files <- list.files(
  path = ANALYSIS_ROOT,
  pattern = "^results\\.csv$",
  recursive = TRUE,
  full.names = TRUE
)

if (length(csv_files) == 0) {

  existing_dirs <- list.dirs(
    ANALYSIS_ROOT,
    recursive = FALSE,
    full.names = FALSE
  )

  stop(
    "\n",
    "No results.csv files found.\n\n",
    "Current directory:\n",
    "  ", RUN_DIR, "\n\n",
    "Existing directories:\n",
    paste("  -", existing_dirs, collapse = "\n")
  )
}

cat("Found", length(csv_files), "results.csv files\n")

# ------------------------------------------------------------
# 2. slice レベルで結合（QC前・全結果）
# ------------------------------------------------------------
all_results <- map_dfr(csv_files, function(f) {

  df <- read_csv(f, show_col_types = FALSE)

  # Use 0 if angle_used is unavailable.
angle_used <- if ("angle_used" %in% names(df)) {
  as.numeric(df$angle_used[1])
} else {
  0
}

  slice_dir <- basename(dirname(f))          # run...-ROI01-01
  roi_dir   <- basename(dirname(dirname(f))) # run...-ROI01

  # Extract ROI and slice identifiers.
  ROI_id <- str_extract(roi_dir, "ROI[0-9]+") %>%
    str_remove("ROI") %>% as.integer()

  slice_id <- str_extract(slice_dir, "-[0-9]+$") %>%
    str_remove("-") %>% as.integer()

  # Extract metadata from folder names.
  base <- str_remove(roi_dir, "-ROI[0-9]+$")

  analysis  <- str_extract(base, "^run[0-9]{8}")
  batch     <- str_extract(base, "(?<=-)[^-]+(?=-)")
  condition <- str_extract(base, "[^-]+$")

  experiment <- str_extract(RUN_NAME, "exp[0-9]{8}")

  if ("migrated_area_px" %in% names(df)) {
    migrated_area <- df$migrated_area_px
  } else if ("invaded_area_px" %in% names(df)) {
    migrated_area <- df$invaded_area_px
  } else {
    migrated_area <- NA_real_
  }

  tibble(
    slice_key = slice_dir,

    analysis   = analysis,
    experiment = experiment,
    batch      = tolower(batch),
    condition  = tolower(condition),
    ROI_id     = ROI_id,
    slice_id   = slice_id,
    height_px = if ("height_px" %in% names(df)) as.numeric(df$height_px[1]) else NA_real_,
    width_px  = if ("width_px"  %in% names(df)) as.numeric(df$width_px[1])  else NA_real_,
    wound_area_px     = df$wound_area_px,
    migrated_area_px  = migrated_area,
    remaining_area_px = df$remaining_area_px,
    healing_ratio     = as.numeric(df$healing_ratio),
    angle_used        = angle_used,
    source_file = f,
    analysis_height_px = if ("analysis_height_px" %in% names(df)) as.numeric(df$analysis_height_px[1]) else NA_real_,
    analysis_width_px  = if ("analysis_width_px"  %in% names(df)) as.numeric(df$analysis_width_px[1])  else NA_real_,
  )
})

# ------------------------------------------------------------
# Optional: join TIFF image metadata (48hr)
# - Only if size columns are missing
# - Only if tiff_image_metadata.xlsx exists
# ------------------------------------------------------------

required_cols <- c("height_px", "width_px")
tiff_meta_path <- file.path(RUN_DIR, "tiff_image_metadata.csv")

need_tiff_join <- file.exists(tiff_meta_path) &&
  (
    !all(required_cols %in% names(all_results)) ||
    any(is.na(all_results$height_px)) ||
    any(is.na(all_results$width_px))
  )

if (need_tiff_join) {

  tiff_meta_48hr <- readr::read_csv(tiff_meta_path, show_col_types = FALSE) %>%
    dplyr::filter(stringr::str_detect(file_name, "-48hr\\.tif$")) %>%
    dplyr::mutate(
      slice_key = stringr::str_remove(file_name, "-48hr\\.tif$")
    )

  all_results <- all_results %>%
    dplyr::left_join(
      tiff_meta_48hr,
      by = "slice_key",
      suffix = c("", "_tiff")
    ) %>%
    dplyr::mutate(
      height_px = dplyr::coalesce(height_px, height_px_tiff),
      width_px  = dplyr::coalesce(width_px,  width_px_tiff)
    ) %>%
    dplyr::select(-dplyr::ends_with("_tiff"))
}

all_results <- all_results %>%
  dplyr::mutate(
    is_rotated = !is.na(angle_used) & angle_used != 0,
    rotation_deg = ifelse(is.na(angle_used), NA_real_, abs(angle_used)),

    analysis_height_px = ifelse(
      is_rotated,
      height_px - 2 * floor(height_px * 0.05),
      height_px
    ),

    analysis_width_px = ifelse(
      is_rotated,
      width_px - 2 * floor(width_px * 0.05),
      width_px
    )
  )

# --- 保存 ---
csv_all <- file.path(RUN_DIR, "ScratchAssay_Cellpose_all_results.csv")
write_csv(all_results, csv_all)

cat("Saved:", csv_all, "\n")

# ------------------------------------------------------------
# 3. Validate QC folders and determine QC-passed slices
# ------------------------------------------------------------

QC_DIR <- file.path(
  RUN_DIR,
  "QC_candidates_48hr_overlay"
)

QC_REJECTED_DIR <- file.path(
  RUN_DIR,
  "QC_rejected_48hr_overlay"
)

if (!dir.exists(QC_DIR)) {
  stop(
    "\nQC candidate folder not found:\n  ",
    QC_DIR
  )
}

if (!dir.exists(QC_REJECTED_DIR)) {
  stop(
    "\nQC rejected folder not found:\n  ",
    QC_REJECTED_DIR
  )
}

qc_pngs <- list.files(
  QC_DIR,
  pattern = "_qc\\.png$",
  full.names = FALSE,
  ignore.case = TRUE
)

qc_rejected_pngs <- list.files(
  QC_REJECTED_DIR,
  pattern = "_qc\\.png$",
  full.names = FALSE,
  ignore.case = TRUE
)

cat("\n=== QC folder check ===\n")
cat("QC candidates:", length(qc_pngs), "files\n")
cat("QC rejected  :", length(qc_rejected_pngs), "files\n")

# Stop if no QC-passed images are available.
if (length(qc_pngs) == 0) {
  stop(
    "\nNo QC-passed PNGs found in:\n  ",
    QC_DIR
  )
}

# Windows file systems are case-insensitive.
# Convert filenames to lowercase before checking duplicates.
duplicated_names_lower <- intersect(
  tolower(qc_pngs),
  tolower(qc_rejected_pngs)
)

duplicated_names <- qc_pngs[
  tolower(qc_pngs) %in% duplicated_names_lower
]

# Prompt the user before continuing.
confirm_continue <- function(message_text) {

  cat("\n")
  cat(message_text, "\n")
  cat("Continue the analysis? [y/yes to continue]: ")

  # User confirmation is available only in interactive sessions.
  if (!interactive()) {
    stop(
      "\nNon-interactive execution detected.\n",
      "Please review the QC folders before running the analysis again."
    )
  }

  answer <- trimws(tolower(readLines(n = 1)))

  if (!(answer %in% c("y", "yes"))) {
    stop("\nAnalysis cancelled by the user.")
  }

  cat("Continuing analysis.\n")
}

# Warn if duplicate filenames exist.
if (length(duplicated_names) > 0) {

  cat("\nWARNING: Duplicate filenames were found in both QC folders.\n")

  cat(
    paste0("  - ", duplicated_names),
    sep = "\n"
  )
  cat("\n")

  confirm_continue(
    paste0(
      length(duplicated_names),
      " duplicate filename(s) were found."
    )
  )
}

# Warn if no rejected QC images are present.
if (length(qc_rejected_pngs) == 0) {

  confirm_continue(
    paste0(
      "No images were found in QC_rejected_48hr_overlay.\n",
      "Please confirm that the QC review has been completed."
    )
  )
}

cat("QC folder check completed.\n\n")

qc_pass_table <- tibble(
  file = qc_pngs
) %>%
  mutate(
    # Remove the "_qc.png" suffix.
    slice_key = str_remove(file, "_qc\\.png$")
  ) %>%
  select(slice_key) %>%
  distinct() %>%
  mutate(qc_pass = TRUE)

# ------------------------------------------------------------
# Apply QC filtering
# ------------------------------------------------------------
all_results_qc <- all_results %>%
  inner_join(
    qc_pass_table,
    by = "slice_key"
  )

cat(
  "QC passed slices:",
  n_distinct(all_results_qc$slice_key),
  "\n"
)


# ------------------------------------------------------------
# 4. Export slice-level summary
# ------------------------------------------------------------
# If no cells are detected within the initial wound region at 48 hr,
# healing_ratio is recorded as NA.
#
# Because only the initial wound region is analyzed at 48 hr,
# missing values are interpreted as no detected migration and
# replaced with 0.

slice_level <- all_results_qc %>%
  select(
    slice_key,
    analysis, experiment, batch, condition,
    ROI_id, slice_id,
    wound_area_px,
    migrated_area_px,
    healing_ratio,
    height_px, width_px,
    angle_used, 
    analysis_height_px, analysis_width_px
  ) %>%
  mutate(
    healing_ratio = if_else(
      is.na(healing_ratio),
      0,
      healing_ratio
    )
  )

write_csv(slice_level, csv_slice)
cat("Saved:", csv_slice, "\n")

# ------------------------------------------------------------
# Finished
# ------------------------------------------------------------
cat("\nScratch Assay Cellpose summary completed.\n")