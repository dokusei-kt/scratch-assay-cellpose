# ============================================================
# Scratch Assay STEP4 Analysis Pipeline
# ============================================================
# Entry point for STEP4 of the Scratch Assay analysis workflow.
#
# This script:
#   • Applies slice-level QC decisions
#   • Summarizes migration measurements
#   • Generates figures
#   • Performs statistical analysis
#   • Exports result tables and figures
#
# Run this script from the experiment directory
# (scratch-assay-data/cellpose_result/expXXXX).
# ============================================================

# ------------------------------------------------------------
# Initialization
# ------------------------------------------------------------
rm(list = ls())

message("Running STEP4 analysis pipeline...")

# ------------------------------------------------------------
# Execution settings
# ------------------------------------------------------------
RUN_STEP4_SUMMARY <- TRUE   # Apply QC and summarize results
RUN_STEP4_PLOT    <- TRUE   # Generate figures and perform statistical analysis

# ------------------------------------------------------------
# STEP4 summary
# ------------------------------------------------------------
if (RUN_STEP4_SUMMARY) {

  message("Running STEP4 summary...")
  source("../../../scratch-assay-cellpose/scripts/scratch_assay_cellpose_full_summary.R")
  message("STEP4 summary completed.")
}

# ------------------------------------------------------------
# STEP4 plotting
# ------------------------------------------------------------
if (RUN_STEP4_PLOT) {

  message("Running STEP4 plotting...")
  source("../../../scratch-assay-cellpose/scripts/scratch_assay_cellpose_plot.R")
  message("STEP4 plotting completed.")
}

# ------------------------------------------------------------
# Finished
# ------------------------------------------------------------
message("STEP4 analysis pipeline completed successfully.")