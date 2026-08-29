# ============================================================
# Scratch Assay plotting and statistical analysis
# scratch_assay_cellpose_plot.R
# ============================================================
#
# This script generates summary figures and performs statistical
# analysis using slice-level Scratch Assay migration data.
#
# Statistical model:
#   migrated_per_height ~ width_c + condition
#
# For single-condition analyses:
#   migrated_per_height ~ width_c
#
# RMI is used for visualization only. Statistical significance is
# determined from the linear model and emmeans-based contrasts.
#
# For detailed usage and directory structure, see MANUAL.md.
# For revision history, see CHANGELOG.md.
# ============================================================

# =======================================
# Required packages
# =======================================
pkg_list <- c(
  "tidyverse",
  "purrr",
  "ggplot2",
  "patchwork",
  "multcompView",
  "emmeans",
  "tools"
)

for (pkg in pkg_list) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
  suppressMessages(library(pkg, character.only = TRUE))
}

# =======================================
# Experiment directory
# =======================================
RUN_DIR  <- getwd()
RUN_NAME <- basename(RUN_DIR)

cat("📂 Run directory:", RUN_DIR, "\n")
cat("🏷️ Run name:", RUN_NAME, "\n")

# =======================================
# Load analysis configuration
# =======================================
CONFIG_PATH <- "analysis_config.csv"

if (file.exists(CONFIG_PATH)) {

  config <- readr::read_csv(
    CONFIG_PATH,
    show_col_types = FALSE
  )

} else {

  config <- tibble::tibble(
    key = character(),
    value = character()
  )
}

print(config)
print(names(config))

# =======================================
# config helper
# =======================================
get_cfg <- function(k, default = NA, required = FALSE) {

  if (!(k %in% config$key)) {

    if (required) {
      stop(paste0("Required config key is missing: ", k))
    }

    return(default)
  }

  val <- config$value[config$key == k][1]

  if (is.na(val) || val == "") {

    if (required) {
      stop(paste0("Required config value is empty: ", k))
    }

    return(default)
  }

  return(val)
}

get_cfg_num <- function(k, default = NA, required = FALSE) {
  val <- get_cfg(k, default, required)
  return(as.numeric(val))
}

get_cfg_logical <- function(k, default = FALSE) {
  val <- get_cfg(k, default)
  return(toupper(as.character(val)) == "TRUE")
}

# =======================================
# Analysis settings
# =======================================

# STYLE
BASE_FONT_SIZE  <- get_cfg_num("BASE_FONT_SIZE", 12)
TITLE_FONT_SIZE <- get_cfg_num("TITLE_FONT_SIZE", 16)

# X axis
X_AXIS_ANGLE <- get_cfg_num("X_AXIS_ANGLE", 0)

# Wound width filter
WOUND_WIDTH_MIN <- get_cfg_num("WOUND_WIDTH_MIN", 0)
WOUND_WIDTH_MAX <- get_cfg_num("WOUND_WIDTH_MAX", Inf)

# Reference condition for RMI normalization
# - Use the internal condition name found in slice_level.csv / all_results.csv.
# - If blank, the first condition level is used.
# - Example in analysis_config.csv:
#     REFERENCE_CONDITION,none
REFERENCE_CONDITION <- get_cfg("REFERENCE_CONDITION", NA)

# Figure size
PLOT_WIDTH_INCH  <- get_cfg_num("PLOT_WIDTH_INCH", 14)
PLOT_HEIGHT_INCH <- get_cfg_num("PLOT_HEIGHT_INCH", 12)

# condition_design.csv
USE_CONDITION_DESIGN_CSV <- get_cfg_logical(
  "USE_CONDITION_DESIGN_CSV",
  file.exists("condition_design.csv")
)

CONDITION_DESIGN_PATH <- get_cfg(
  "CONDITION_DESIGN_PATH",
  "condition_design.csv"
)

# ============================================
# Output directories
# ============================================
OUT_DIR <- RUN_DIR

PLOT_DATA_DIR <- file.path(OUT_DIR, "plot_data")
PLOT_OUTPUT_DIR <- file.path(OUT_DIR, "plot_output")

dir.create(PLOT_DATA_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(PLOT_OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)


# --------------------------------------------
# Load slice-level data
# --------------------------------------------
slice_level <- read_csv(
  file.path(RUN_DIR, "ScratchAssay_healing_ratio_slice_level.csv"),
  show_col_types = FALSE
)

# ------------------------------------------------------------
# condition order / color control
# ------------------------------------------------------------
cond_colors <- NULL
cond_labels <- NULL

if (
  USE_CONDITION_DESIGN_CSV &&
  file.exists(CONDITION_DESIGN_PATH)
) {

  design <- readr::read_csv(
    CONDITION_DESIGN_PATH,
    show_col_types = FALSE
  )

  cat("📄 condition design:", CONDITION_DESIGN_PATH, "\n")

  if ("order" %in% names(design)) {

    design <- design %>%
      arrange(order)

  }

  ordered_conditions <- design$condition

  slice_level$condition <- factor(
    slice_level$condition,
    levels = ordered_conditions
  )

  if ("color" %in% names(design)) {

    cond_colors <- setNames(
      design$color,
      design$condition
    )
  }

  if ("label" %in% names(design)) {

    cond_labels <- setNames(
      design$label,
      design$condition
    )
  }

} else {

  slice_level$condition <- forcats::fct_inorder(
    slice_level$condition
  )
}

# =======================================
# Convert numeric columns
# =======================================
slice_level <- slice_level %>%
  mutate(
    wound_area_px       = as.numeric(wound_area_px),
    analysis_height_px  = as.numeric(analysis_height_px),
    migrated_area_px    = as.numeric(migrated_area_px),
    healing_ratio       = as.numeric(healing_ratio)
  )

# =======================================
# Prepare plotting data
# =======================================
plot_df <- slice_level %>%
  mutate(
    wound_width_px      = wound_area_px / analysis_height_px,
    migrated_per_height = migrated_area_px / analysis_height_px
  ) %>%
  filter(!is.na(condition)) %>%
  droplevels()

# --------------------------------------------
# Common plotting settings
# --------------------------------------------
theme_common <- theme_classic(base_size = BASE_FONT_SIZE) +
  theme(
    legend.position = "none",

    plot.margin = margin(
      t = 5,
      r = 40,
      b = 30,
      l = 5
    )
  )

theme_common <- theme_common +
  theme(
    plot.title    = element_text(size = BASE_FONT_SIZE * 0.8),
    plot.subtitle = element_text(size = BASE_FONT_SIZE * 0.5)
  )

theme_xangle <- theme(
  axis.text.x = element_text(
    angle = X_AXIS_ANGLE,
    hjust = ifelse(X_AXIS_ANGLE == 0, 0.5, 1),
    vjust = ifelse(X_AXIS_ANGLE == 0, 0.5, 1)
  )
)

# Apply condition-specific labels and colors.
apply_condition_scales <- function(p) {

  if (!is.null(cond_colors)) {
    p <- p +
      scale_color_manual(values = cond_colors) +
      scale_fill_manual(values = cond_colors)
  }

  if (!is.null(cond_labels)) {
    p <- p +
      scale_x_discrete(labels = cond_labels)
  }

  p
}

# ------------------------------------------------------------
# Figure 1. Healing ratio by condition
# ------------------------------------------------------------
p1 <- ggplot(
  slice_level,
  aes(
    x = condition,
    y = healing_ratio,
    color = condition,
    fill  = condition
  )
) +
#  geom_violin(
#    alpha = 0.4, 
#    trim = FALSE
#  ) +
  geom_jitter(
    position = position_jitter(
      width = 0.15,
      height = 0,
      seed = 42
    ),
    size = 1.6,
    alpha = 0.6
  ) +
  labs(
    x = "Condition",
    y = "Healing ratio"
  ) +
  theme_common + theme_xangle

p1 <- apply_condition_scales(p1)

# ------------------------------------------------------------
# Figure 2. Healing ratio versus wound width
# ------------------------------------------------------------
# Compute positions for condition labels on the regression lines.

label_healing <- plot_df %>%
  group_by(condition) %>%
  filter(n() >= 2) %>%
  summarise(
    max_x = max(wound_width_px, na.rm = TRUE),
    model = list(lm(healing_ratio ~ wound_width_px)),
    .groups = "drop"
  ) %>%
  mutate(
    label_x = max_x,
    label_y = map2_dbl(
      model, label_x,
      ~ predict(.x, newdata = data.frame(wound_width_px = .y))
    )
  )

p2 <- ggplot(
  plot_df,
  aes(
    x = wound_width_px,
    y = healing_ratio,
    color = condition
  )
) +
  geom_point(alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", se = FALSE) +
  geom_text(
    data = label_healing,
    aes(
      x = label_x,
      y = label_y,
      label = condition,
      color = condition
    ),
    hjust = -0.1,
    size = BASE_FONT_SIZE * 0.3,
    show.legend = FALSE
  ) +
  labs(
    x = "Wound width (px)",
    y = "Healing ratio"
  ) +
  theme_common +
  coord_cartesian(clip = "off")

if (!is.null(cond_colors)) {
  p2 <- p2 + scale_color_manual(values = cond_colors)
}

# ------------------------------------------------------------
# Figure 3. Healing ratio by condition (width-filtered)
# ------------------------------------------------------------
slice_level_width_filtered <- slice_level %>%
  mutate(
    wound_width_px = wound_area_px / analysis_height_px
  ) %>%
  filter(
    wound_width_px >= WOUND_WIDTH_MIN,
    wound_width_px <= WOUND_WIDTH_MAX
  )

p3 <- ggplot(
  slice_level_width_filtered,
  aes(
    x = condition,
    y = healing_ratio,
    color = condition,
    fill  = condition
  )
) +
#  geom_violin(
#    alpha = 0.4,
#    trim = FALSE
#  ) +
  geom_jitter(
    position = position_jitter(
      width = 0.15,
      height = 0,
      seed = 42
    ),
    size = 1.6,
    alpha = 0.6
  ) +
  labs(
    x = "Condition",
    y = "Healing ratio"
  ) +
  theme_common + theme_xangle

width_max_label <- ifelse(
  is.infinite(WOUND_WIDTH_MAX),
  "Inf",
  sprintf("%.0f", WOUND_WIDTH_MAX)
)

p3 <- p3 +
  labs(
    title = sprintf(
      "Wound width range: %.0f–%s px",
      WOUND_WIDTH_MIN,
      width_max_label
    )
  )

p3 <- apply_condition_scales(p3)

# ------------------------------------------------------------
# Figure 4. Migration distance versus wound width
# ------------------------------------------------------------
# Compute positions for condition labels on the regression lines.

label_migration <- plot_df %>%
  group_by(condition) %>%
  filter(n() >= 2) %>%
  summarise(
    max_x = max(wound_width_px, na.rm = TRUE),
    model = list(lm(migrated_per_height ~ wound_width_px)),
    .groups = "drop"
  ) %>%
  mutate(
    label_x = max_x,
    label_y = map2_dbl(
      model, label_x,
      ~ predict(.x, newdata = data.frame(wound_width_px = .y))
    )
  )

p4 <- ggplot(
  plot_df,
  aes(
    x = wound_width_px,
    y = migrated_per_height,
    color = condition
  )
) +
  geom_point(alpha = 0.6, size = 2) +
  geom_smooth(method = "lm", se = FALSE) +
  geom_text(
    data = label_migration,
    aes(
      x = label_x,
      y = label_y,
      label = condition,
      color = condition
    ),
    hjust = -0.1,
    size = BASE_FONT_SIZE * 0.3,
    show.legend = FALSE
  ) +
  labs(
    x = "Wound width (px)",
    y = "Migration distance (px)"
  ) +
  theme_common +
  coord_cartesian(clip = "off")

p4 <- p4 +
  labs(
    title = "",
    subtitle = "Migration distance = migrated area / analysis height"
  )

if (!is.null(cond_colors)) {
  p4 <- p4 + scale_color_manual(values = cond_colors)
}

# ------------------------------------------------------------
# Width-dependency analysis
# ------------------------------------------------------------

# Prepare data for linear-model analysis.
mig_model_df <- plot_df %>%
  filter(
    !is.na(migrated_per_height),
    !is.na(wound_width_px),
    !is.na(condition)
  ) %>%
  mutate(
    width_c = wound_width_px - mean(wound_width_px, na.rm = TRUE)
  )

# Fit the standard linear model.
#
# Statistical model:
#   migrated_per_height ~ width_c + condition
#
# For single-condition analyses:
#   migrated_per_height ~ width_c

n_groups_mig <- n_distinct(mig_model_df$condition)

if (n_groups_mig >= 2) {

  fit_mig <- lm(
    migrated_per_height ~ width_c + condition,
    data = mig_model_df
  )

} else {

  fit_mig <- lm(
    migrated_per_height ~ width_c,
    data = mig_model_df
  )

}

cat("Statistical model (all data):\n")
print(formula(fit_mig))

# ============================================
# Helper functions for RMI visualization
# ============================================
resolve_reference_condition <- function(condition_factor, requested_ref = NA) {
  cond_levels <- levels(droplevels(condition_factor))
  if (length(cond_levels) == 0) {
    stop("No condition levels found for RMI normalization.")
  }

  if (is.na(requested_ref) || requested_ref == "") {
    ref <- cond_levels[1]
  } else {
    ref <- as.character(requested_ref)
  }

  if (!(ref %in% cond_levels)) {
    stop(
      paste0(
        "REFERENCE_CONDITION not found in condition levels: ", ref,
        "\nAvailable condition levels: ", paste(cond_levels, collapse = ", ")
      )
    )
  }

  ref
}

get_condition_display_name <- function(cond_value) {
  # REFERENCE_CONDITION uses the internal condition value.
  # When condition_design.csv is available, return its display label.
  if (exists("condition_design") && is.data.frame(condition_design)) {
    if (all(c("condition", "label") %in% names(condition_design))) {
      hit <- condition_design %>% dplyr::filter(.data$condition == cond_value)
      if (nrow(hit) > 0 && !is.na(hit$label[1]) && hit$label[1] != "") {
        return(as.character(hit$label[1]))
      }
    }
  }
  as.character(cond_value)
}

calc_ref_mean <- function(dat, ref_condition) {
  ref_values <- dat %>%
    dplyr::filter(.data$condition == ref_condition) %>%
    dplyr::pull(.data$migration_norm)

  out <- mean(ref_values, na.rm = TRUE)
  if (is.na(out) || out == 0) {
    warning("Reference mean for RMI normalization is NA or 0. Falling back to 1.")
    out <- 1
  }
  out
}

make_rmi_title <- function(
    W0_value = NA, 
    ref_display = NA, 
    p_value = NA, 
    width_filter_label = NULL
  ) {
  # RMI panels are visualization-only.
  # Statistical results are shown in the summary panels.
  if (!is.null(width_filter_label) && width_filter_label != "") {
    return(width_filter_label)
  }
  NULL
}

# ============================================
# Calculate relative migration index
# ============================================
W0 <- median(plot_df$wound_width_px, na.rm = TRUE)
Wbar <- mean(mig_model_df$wound_width_px, na.rm = TRUE)

tmp_now <- mig_model_df %>%
  mutate(
    width_c = wound_width_px - Wbar
  )

tmp_W0 <- tmp_now %>%
  mutate(
    width_c = W0 - Wbar
  )

p7_raw <- tmp_now %>%
  mutate(
    yhat_now = predict(fit_mig, newdata = tmp_now),
    yhat_W0  = predict(fit_mig, newdata = tmp_W0),
    migration_norm =
      migrated_per_height -
      yhat_now +
      yhat_W0
  )

# Resolve the reference condition for RMI normalization
REFERENCE_CONDITION_RESOLVED <- resolve_reference_condition(
  p7_raw$condition,
  REFERENCE_CONDITION
)
REFERENCE_CONDITION_LABEL <- get_condition_display_name(REFERENCE_CONDITION_RESOLVED)

ref_mean <- calc_ref_mean(p7_raw, REFERENCE_CONDITION_RESOLVED)

p7_raw <- p7_raw %>%
  mutate(
    migration_ratio = migration_norm / ref_mean
  )

# Summary statistics for visualization
p7_summary <- p7_raw %>%
  group_by(condition) %>%
  summarise(
    mean = mean(migration_ratio, na.rm = TRUE),
    sd = sd(migration_ratio, na.rm = TRUE),
    lwr = mean - sd,
    upr = mean + sd,
    .groups = "drop"
  )

# ============================================
# Derive condition letters from the linear model
# ============================================
# RMI itself is not statistically tested.
# Significance letters are based on estimated marginal means
# from the linear model.

make_lm_condition_letters <- function(
    fit,
    condition_levels,
    width_c_ref = 0
) {

  out <- list(
    letters = NULL,
    p_display = NA_real_,
    contrasts = tibble::tibble(),
    vs_control = tibble::tibble(),
    joint = tibble::tibble(),
    emmeans = tibble::tibble(),
    model_info = tibble::tibble()
  )

  if (length(condition_levels) < 2) {
    return(out)
  }

  control_condition <- condition_levels[1]
  adjust_method <- "tukey"

  emm <- emmeans::emmeans(
    fit,
    specs = "condition",
    at = list(width_c = width_c_ref)
  )

  emmeans_tbl <- summary(
    emm,
    infer = c(TRUE, TRUE)
  ) %>%
    tibble::as_tibble()

  joint_tbl <- tryCatch(
    emmeans::joint_tests(
      fit,
      at = list(width_c = width_c_ref)
    ) %>%
      tibble::as_tibble(),
    error = function(e) tibble::tibble()
  )

  if (nrow(joint_tbl) > 0 && "model term" %in% names(joint_tbl)) {
    cond_joint <- joint_tbl %>%
      dplyr::filter(.data[["model term"]] == "condition")

    if (nrow(cond_joint) > 0 && "p.value" %in% names(cond_joint)) {
      out$p_display <- cond_joint$p.value[1]
    }
  }

  contrast_tbl <- summary(
    pairs(
      emm,
      adjust = adjust_method
    ),
    infer = c(TRUE, TRUE)
  ) %>%
    tibble::as_tibble()

  contrast_parts <- stringr::str_split_fixed(
    contrast_tbl$contrast,
    " - ",
    2
  )

  vs_control_tbl <- contrast_tbl %>%
    dplyr::mutate(
      condition_1 = contrast_parts[, 1],
      condition_2 = contrast_parts[, 2]
    ) %>%
    dplyr::filter(
      condition_1 == control_condition |
        condition_2 == control_condition
    ) %>%
    dplyr::mutate(
      control = control_condition,
      treatment = dplyr::if_else(
        condition_1 == control_condition,
        condition_2,
        condition_1
      ),

      # 出力は常に treatment - control に統一
      estimate = dplyr::if_else(
        condition_1 == control_condition,
        -estimate,
        estimate
      ),
      t.ratio = dplyr::if_else(
        condition_1 == control_condition,
        -t.ratio,
        t.ratio
      ),

      # 信頼区間の向きも treatment - control に合わせる
      lower.CL_new = dplyr::if_else(
        condition_1 == control_condition,
        -upper.CL,
        lower.CL
      ),
      upper.CL_new = dplyr::if_else(
        condition_1 == control_condition,
        -lower.CL,
        upper.CL
      ),

      significance = dplyr::case_when(
        p.value < 0.001 ~ "***",
        p.value < 0.01  ~ "**",
        p.value < 0.05  ~ "*",
        TRUE            ~ "ns"
      )
    ) %>%
    dplyr::transmute(
      control,
      treatment,
      estimate,
      SE,
      df,
      lower.CL = lower.CL_new,
      upper.CL = upper.CL_new,
      t.ratio,
      p.value,
      significance
    )

  model_info_tbl <- tibble::tibble(
    response = all.vars(stats::formula(fit))[1],
    model = paste(deparse(stats::formula(fit)), collapse = " "),
    reference_width_c = width_c_ref,
    control_condition = control_condition,
    emmeans_specification = "condition at fixed width_c",
    p_adjustment = adjust_method,
    r_version = R.version.string,
    emmeans_version = as.character(utils::packageVersion("emmeans"))
  )

  out$contrasts <- contrast_tbl
  out$vs_control <- vs_control_tbl
  out$joint <- joint_tbl
  out$emmeans <- emmeans_tbl
  out$model_info <- model_info_tbl

  if (length(condition_levels) == 2) {
    p_pair <- contrast_tbl$p.value[1]
    out$p_display <- p_pair

    out$letters <- tibble::tibble(
      condition = factor(condition_levels, levels = condition_levels),
      .letters = if (
        is.na(p_pair) || p_pair >= 0.05
      ) {
        c("a", "a")
      } else {
        c("a", "b")
      }
    )

    return(out)
  }

  pvals <- contrast_tbl$p.value
  names(pvals) <- gsub(
    " - ",
    "-",
    contrast_tbl$contrast,
    fixed = TRUE
  )

  pvals_clean <- pvals[!is.na(pvals)]

  if (length(pvals_clean) > 0) {
    cld <- multcompView::multcompLetters(pvals_clean)$Letters

    letters_tmp <- tibble::tibble(
      condition = names(cld),
      .letters = unname(cld)
    )

    out$letters <- tibble::tibble(
      condition = factor(condition_levels, levels = condition_levels)
    ) %>%
      dplyr::left_join(
        letters_tmp,
        by = "condition"
      )
  }

  out
}

# ============================================
# Statistical test
# ============================================
# RMI is NOT tested directly.
# Significance letters and p-values are derived from the standard LM:
# migrated_per_height ~ width_c + condition

letters_df_p7 <- NULL
p_display_p7  <- NA
lm_stats_p7 <- make_lm_condition_letters(
  fit = fit_mig,
  condition_levels = levels(droplevels(p7_raw$condition)),
  width_c_ref = W0 - Wbar
)
letters_df_p7 <- lm_stats_p7$letters
p_display_p7  <- lm_stats_p7$p_display
lm_contrasts_p7 <- lm_stats_p7$contrasts
lm_vs_control_p7 <- lm_stats_p7$vs_control
lm_joint_p7 <- lm_stats_p7$joint
lm_emmeans_p7 <- lm_stats_p7$emmeans
lm_model_info_p7 <- lm_stats_p7$model_info

# ============================================
# Plot p7
# ============================================

p7 <- ggplot() +

# Violin
#  geom_violin(
#    data = p7_raw,
#    aes(
#      x = condition,
#      y = migration_ratio,
#      fill = condition
#    ),
#    alpha = 0.35,
#    trim = FALSE,
#    color = "black"
#  ) +

  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.4
  ) +

  # Raw data
  geom_jitter(
    data = p7_raw,
    aes(
      x = condition,
      y = migration_ratio,
      color = condition
    ),
    position = position_jitter(
      width = 0.15,
      height = 0,
      seed = 42
    ),
    alpha = 0.6,
    size = 1.6
  ) +
  # Error bar
  geom_errorbar(
    data = p7_summary,
    aes(
      x = condition,
      ymin = lwr,
      ymax = upr,
    ),
    color = "black",
    width = 0.15
  ) +
  # Mean point
  geom_point(
    data = p7_summary,
    aes(
      x = condition,
      y = mean
    ),
    shape = 21,
    size = 4,
    stroke = 1.2,
    fill = "white",
    color = "black"
  ) +

  labs(
    x = "Condition",
    y = "Relative migration index",
    title = make_rmi_title(
      W0_value = W0,
      ref_display = REFERENCE_CONDITION_LABEL,
      p_value = p_display_p7
    ),
    subtitle = NULL
  ) +
  theme_common + theme_xangle

# ------------------------------------------------------------
# Significance letters
# ------------------------------------------------------------

if (!is.null(letters_df_p7)) {

  letters_df_p7$condition <- factor(
    letters_df_p7$condition,
    levels = levels(slice_level$condition)
  )

  y_rng_p7 <- range(p7_raw$migration_ratio, na.rm = TRUE)
  y_pos_p7 <- y_rng_p7[2] + 0.12 * diff(y_rng_p7)

  p7 <- p7 +
    geom_text(
      data = letters_df_p7,
      aes(
        x = condition,
        y = y_pos_p7,
        label = .letters
      ),
      inherit.aes = FALSE,
      size = BASE_FONT_SIZE * 0.35
    )
}

p7 <- apply_condition_scales(p7)


# ------------------------------------------------------------
# Prepare width-filtered data
# ------------------------------------------------------------
plot_df_wf <- plot_df %>%
  filter(
    wound_width_px >= WOUND_WIDTH_MIN,
    wound_width_px <= WOUND_WIDTH_MAX
  )

# Prepare width-filtered data for the linear model.
mig_model_df_wf <- plot_df_wf %>%
  filter(
    !is.na(migrated_per_height),
    !is.na(wound_width_px),
    !is.na(condition)
  ) %>%
  mutate(
    width_c = wound_width_px - mean(wound_width_px, na.rm = TRUE)
  )

# Fit the width-filtered linear model.
# The same model specification is used for the sensitivity analysis.

n_groups_mig_wf <- n_distinct(mig_model_df_wf$condition)

if (n_groups_mig_wf >= 2) {

  fit_mig_wf <- lm(
    migrated_per_height ~ width_c + condition,
    data = mig_model_df_wf
  )

} else {

  fit_mig_wf <- lm(
    migrated_per_height ~ width_c,
    data = mig_model_df_wf
  )

}

# Display the fitted model formula.
cat("Statistical model (width-filtered):\n")
print(formula(fit_mig_wf))

# ============================================
# p7 (width-filtered)
# ============================================

# ----------------------------
# Check required objects
# ----------------------------
stopifnot(exists("plot_df_wf"))
stopifnot(exists("mig_model_df_wf"))
stopifnot(exists("fit_mig_wf"))

# ----------------------------
# Reference width
# ----------------------------
W0_wf   <- median(plot_df_wf$wound_width_px, na.rm = TRUE)
Wbar_wf <- mean(mig_model_df_wf$wound_width_px, na.rm = TRUE)

# ----------------------------
# Prepare prediction datasets
# ----------------------------
tmp_now_wf <- mig_model_df_wf %>%
  mutate(
    width_c = wound_width_px - Wbar_wf
  )

tmp_W0_wf <- tmp_now_wf %>%
  mutate(
    width_c = W0_wf - Wbar_wf
  )

# ----------------------------
# Calculate normalized migration
# ----------------------------
p7_raw_wf <- tmp_now_wf %>%
  mutate(
    yhat_now = predict(fit_mig_wf, newdata = tmp_now_wf),
    yhat_W0  = predict(fit_mig_wf, newdata = tmp_W0_wf),
    migration_norm =
      migrated_per_height -
      yhat_now +
      yhat_W0
  )

# ----------------------------
# Normalize to the reference condition
# ----------------------------
REFERENCE_CONDITION_RESOLVED_WF <- resolve_reference_condition(
  p7_raw_wf$condition,
  REFERENCE_CONDITION
)
REFERENCE_CONDITION_LABEL_WF <- get_condition_display_name(REFERENCE_CONDITION_RESOLVED_WF)

ref_mean_wf <- calc_ref_mean(p7_raw_wf, REFERENCE_CONDITION_RESOLVED_WF)

p7_raw_wf <- p7_raw_wf %>%
  mutate(
    migration_ratio = migration_norm / ref_mean_wf
  )

# ----------------------------
# Summary statistics
# ----------------------------
p7_summary_wf <- p7_raw_wf %>%
  group_by(condition) %>%
  summarise(
    mean = mean(migration_ratio, na.rm = TRUE),
    sd   = sd(migration_ratio, na.rm = TRUE),
    lwr  = mean - sd,
    upr  = mean + sd,
    .groups = "drop"
  )

# ----------------------------
# Statistical test
# ----------------------------
# RMI is NOT tested directly.
# Significance letters and p-values are derived from the standard LM.
letters_df_p7_wf <- NULL
p_display_p7_wf  <- NA
lm_stats_p7_wf <- make_lm_condition_letters(
  fit = fit_mig_wf,
  condition_levels = levels(droplevels(p7_raw_wf$condition)),
  width_c_ref = W0_wf - Wbar_wf
)
letters_df_p7_wf <- lm_stats_p7_wf$letters
p_display_p7_wf  <- lm_stats_p7_wf$p_display
lm_contrasts_p7_wf <- lm_stats_p7_wf$contrasts
lm_vs_control_p7_wf <- lm_stats_p7_wf$vs_control
lm_joint_p7_wf <- lm_stats_p7_wf$joint
lm_emmeans_p7_wf <- lm_stats_p7_wf$emmeans
lm_model_info_p7_wf <- lm_stats_p7_wf$model_info

# ----------------------------
# Plot
# ----------------------------
width_max_label <- ifelse(
  is.infinite(WOUND_WIDTH_MAX),
  "Inf",
  sprintf("%.0f", WOUND_WIDTH_MAX)
)

p7_wf <- ggplot() +

# violin
#  geom_violin(
#    data = p7_raw_wf,
#    aes(
#      x = condition, 
#      y = migration_ratio, 
#      fill = condition
#    ),
#    alpha = 0.35,
#    trim = FALSE,
#    color = "black"
#  ) +

  geom_hline(
    yintercept = 1,
    linetype = "dashed",
    linewidth = 0.4
  ) +

  geom_jitter(
    data = p7_raw_wf,
    aes(
      x = condition,
      y = migration_ratio,
      color = condition
    ),
    position = position_jitter(
      width = 0.15,
      height = 0,
      seed = 42
    ),
    alpha = 0.6,
    size = 1.6
  ) +

  geom_errorbar(
    data = p7_summary_wf,
    aes(x = condition, ymin = lwr, ymax = upr),
    width = 0.15
  ) +

  geom_point(
    data = p7_summary_wf,
    aes(x = condition, y = mean),
    shape = 21,
    size = 4,
    fill = "white",
    color = "black"
  ) +

  labs(
    x = "Condition",
    y = "Relative migration index",
    title = make_rmi_title(
      W0_value = W0_wf,
      ref_display = REFERENCE_CONDITION_LABEL_WF,
      p_value = p_display_p7_wf,
      width_filter_label = sprintf(
        "Width-filtered (%.0f–%s px)",
        WOUND_WIDTH_MIN,
        width_max_label
      )
    ),
    subtitle = NULL
  ) +

  theme_common + theme_xangle

# ----------------------------
# Add significance letters
# ----------------------------
if (!is.null(letters_df_p7_wf) && nrow(letters_df_p7_wf) > 0) {

  letters_df_p7_wf$condition <- factor(
    letters_df_p7_wf$condition,
    levels = levels(plot_df$condition)
  )

  y_rng <- range(p7_raw_wf$migration_ratio, na.rm = TRUE)
  y_pos <- y_rng[2] + 0.12 * diff(y_rng)

  p7_wf <- p7_wf +
    geom_text(
      data = letters_df_p7_wf,
      aes(x = condition, y = y_pos, label = .letters),
      inherit.aes = FALSE,
      size = BASE_FONT_SIZE * 0.35
    )
}

# ----------------------------
# Apply colors and labels
# ----------------------------
if (!is.null(cond_colors)) {
  p7_wf <- p7_wf +
    scale_color_manual(values = cond_colors) +
    scale_fill_manual(values = cond_colors)
}

p7_wf <- apply_condition_scales(p7_wf)

# ============================================
# Statistics summary panels
# ============================================
format_p_value <- function(p) {
  if (length(p) == 0 || is.na(p)) {
    return("NA")
  }
  if (p < 0.001) {
    return(sprintf("%.2e", p))
  }
  sprintf("%.3f", p)
}

format_num <- function(x, digits = 1) {
  if (length(x) == 0 || is.na(x)) {
    return("NA")
  }
  sprintf(paste0("%.", digits, "f"), x)
}

get_first_contrast_text <- function(contrast_tbl) {
  if (is.null(contrast_tbl) || nrow(contrast_tbl) == 0) {
    return(c(
      "Contrast: NA",
      "Estimate: NA",
      "95% CI: NA",
      "P: NA"
    ))
  }

  row <- contrast_tbl[1, , drop = FALSE]

  contrast_name <- if ("contrast" %in% names(row)) as.character(row$contrast[1]) else "condition contrast"
  estimate_txt <- if ("estimate" %in% names(row)) format_num(row$estimate[1], 1) else "NA"
  p_txt <- if ("p.value" %in% names(row)) format_p_value(row$p.value[1]) else "NA"

  if (all(c("lower.CL", "upper.CL") %in% names(row))) {
    ci_txt <- paste0(format_num(row$lower.CL[1], 1), " to ", format_num(row$upper.CL[1], 1))
  } else if (all(c("asymp.LCL", "asymp.UCL") %in% names(row))) {
    ci_txt <- paste0(format_num(row$asymp.LCL[1], 1), " to ", format_num(row$asymp.UCL[1], 1))
  } else {
    ci_txt <- "NA"
  }

  c(
    paste0("Treatment effect (", contrast_name, ")"),
    paste0("Estimate: ", estimate_txt, " px"),
    paste0("95% CI: ", ci_txt, " px"),
    paste0("P: ", p_txt)
  )
}

make_summary_panel <- function(
  title,
  n_all,
  n_filtered,
  W0_value,
  p_value,
  contrast_tbl,
  n_conditions = NA_integer_,
  ref_condition_label = NA,
  note = NULL
) {

  model_txt <- "Model: migration distance ~ width + condition"

  # For 2-condition analyses, the single pairwise contrast is useful and unambiguous.
  # For >=3 conditions, showing only the first contrast would look arbitrary, so the
  # summary panel describes the comparison method and leaves all pairwise results to
  # the output CSV files and compact-letter display on the plot.
  treatment_effect_lines <- if (!is.na(n_conditions) && n_conditions == 2) {
    c("", get_first_contrast_text(contrast_tbl))
  } else if (!is.na(n_conditions) && n_conditions >= 3) {
    c(
      "",
      "Treatment effects: all pairwise comparisons",
      "Full estimates and P values are saved in plot_data"
    )
  } else {
    c("", get_first_contrast_text(contrast_tbl))
  }

  lines <- c(
    title,
    "",
    paste0("n slices: ", n_all),
    if (!is.null(n_filtered)) paste0("n after width filter: ", n_filtered) else NULL,
    paste0("Reference width: ", format_num(W0_value, 1), " px"),
    model_txt,
    "Interaction: not included in final model",
    "Pairwise comparisons: Tukey-adjusted",
    "Letters are derived from the linear model",
    treatment_effect_lines,
    "",
    if (!is.null(note)) note else NULL
  )

  label_text <- paste(lines, collapse = "\n")

  ggplot() +
    annotate(
      "text",
      x = 0, y = 1,
      label = label_text,
      hjust = 0, vjust = 1,
      size = BASE_FONT_SIZE * 0.235,
      lineheight = 0.96
    ) +
    xlim(0, 1) +
    ylim(0, 1) +
    theme_void() +
    theme(
      plot.background = element_rect(color = "grey60", fill = "grey98", linewidth = 0.4),
      plot.margin = margin(8, 8, 8, 8)
    )
}

p_summary <- make_summary_panel(
  title = "Statistical summary (all data)",
  n_all = nrow(p7_raw),
  n_filtered = NULL,
  W0_value = W0,
  p_value = p_display_p7,
  contrast_tbl = lm_contrasts_p7,
  n_conditions = dplyr::n_distinct(p7_raw$condition),
  ref_condition_label = REFERENCE_CONDITION_LABEL,
  note = "RMI is shown for visualization.\nSignificance is derived from the linear model."
)

p_summary_wf <- make_summary_panel(
  title = "Sensitivity analysis (width-filtered)",
  n_all = nrow(p7_raw_wf),
  n_filtered = nrow(p7_raw_wf),
  W0_value = W0_wf,
  p_value = p_display_p7_wf,
  contrast_tbl = lm_contrasts_p7_wf,
  n_conditions = dplyr::n_distinct(p7_raw_wf$condition),
  ref_condition_label = REFERENCE_CONDITION_LABEL_WF,
  note = paste0(
    "Width filter: ", WOUND_WIDTH_MIN, "-", width_max_label, " px\n",
    "RMI is shown for visualization.\n",
    "Significance is derived from the linear model."
  )
)

empty_panel <- patchwork::plot_spacer()

# ============================================
# Graph layout
# ============================================
# Top row: p1 (Healing ratio), p2 (Wound width), spacer.
# Middle row: p4 (Migration vs. wound width), statistical summary, p7 (RMI).
# Bottom row: p3 (Width-filtered healing ratio),
#             width-filtered statistical summary,
#             p7_wf (Width-filtered RMI).

plots <- list(
  p1, p2, empty_panel,
  p4, p_summary, p7,
  p3, p_summary_wf, p7_wf
)

final_plot <- wrap_plots(plots, ncol = 3) +
  plot_annotation(
    title    = "Scratch assay: migration and healing metrics",
    subtitle = paste0(RUN_NAME, " | RMI visualization + linear-model statistics"),
    theme = theme(
      plot.title = element_text(
        size = TITLE_FONT_SIZE,
        hjust = 0.5
      ),
      plot.subtitle = element_text(
        size = BASE_FONT_SIZE * 0.8,
        hjust = 0.5
      )
    )
  )

print(final_plot)

# ============================================
# Save outputs
# ============================================

timestamp <- format(Sys.time(), "%Y%m%d-%H%M%S")

# ============================================
# Save plot data
# ============================================

select_existing <- function(.data, cols) {
  .data %>%
    dplyr::select(dplyr::any_of(cols))
}

base_slice_cols <- c(
  "slice_key", "analysis", "experiment", "batch", "condition",
  "ROI_id", "slice_id", "wound_area_px", "analysis_height_px",
  "migrated_area_px", "healing_ratio", "wound_width_px",
  "width_c", "migrated_per_height", "yhat_now", "yhat_W0",
  "migration_norm", "migration_ratio"
)


empty_letters_tbl <- function() {
  tibble::tibble(
    condition = factor(levels(plot_df$condition), levels = levels(plot_df$condition)),
    .letters = NA_character_
  ) %>%
    dplyr::filter(FALSE)
}

p7_plot_data_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_sliceLevel.csv", RUN_NAME)
)

p7_summary_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_summary.csv", RUN_NAME)
)

p7_letters_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_letters.csv", RUN_NAME)
)

p7_wf_plot_data_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_wf_sliceLevel.csv", RUN_NAME)
)

p7_wf_summary_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_wf_summary.csv", RUN_NAME)
)

p7_wf_letters_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_wf_letters.csv", RUN_NAME)
)

p7_lm_contrasts_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_LM_condition_contrasts.csv", RUN_NAME)
)

p7_lm_joint_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_LM_joint_tests.csv", RUN_NAME)
)

p7_wf_lm_contrasts_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_wf_LM_condition_contrasts.csv", RUN_NAME)
)

p7_wf_lm_joint_file <- file.path(
  PLOT_DATA_DIR,
  sprintf("RMI_wf_LM_joint_tests.csv", RUN_NAME)
)

p7_lm_vs_control_file <- file.path(
  PLOT_DATA_DIR,
  sprintf(
    "RMI_LM_vs_control_tukey.csv",
    RUN_NAME
  )
)

p7_lm_emmeans_file <- file.path(
  PLOT_DATA_DIR,
  sprintf(
    "RMI_LM_emmeans.csv",
    RUN_NAME
  )
)

p7_lm_model_info_file <- file.path(
  PLOT_DATA_DIR,
  sprintf(
    "RMI_LM_model_info.csv",
    RUN_NAME
  )
)

p7_wf_lm_vs_control_file <- file.path(
  PLOT_DATA_DIR,
  sprintf(
    "RMI_wf_LM_vs_control_tukey.csv",
    RUN_NAME
  )
)

p7_wf_lm_emmeans_file <- file.path(
  PLOT_DATA_DIR,
  sprintf(
    "RMI_wf_LM_emmeans.csv",
    RUN_NAME
  )
)

p7_wf_lm_model_info_file <- file.path(
  PLOT_DATA_DIR,
  sprintf(
    "RMI_wf_LM_model_info.csv",
    RUN_NAME
  )
)

write_csv(
  select_existing(p7_raw, base_slice_cols),
  p7_plot_data_file
)

write_csv(
  p7_summary,
  p7_summary_file
)

write_csv(
  if (is.null(letters_df_p7)) empty_letters_tbl() else letters_df_p7,
  p7_letters_file
)

write_csv(
  select_existing(p7_raw_wf, base_slice_cols),
  p7_wf_plot_data_file
)

write_csv(
  p7_summary_wf,
  p7_wf_summary_file
)

write_csv(
  if (is.null(letters_df_p7_wf)) empty_letters_tbl() else letters_df_p7_wf,
  p7_wf_letters_file
)


# ----------------------------
# Save detailed LM statistics
# ----------------------------

# All data
write_csv(
  lm_contrasts_p7,
  p7_lm_contrasts_file
)

write_csv(
  lm_vs_control_p7,
  p7_lm_vs_control_file
)

write_csv(
  lm_joint_p7,
  p7_lm_joint_file
)

write_csv(
  lm_emmeans_p7,
  p7_lm_emmeans_file
)

write_csv(
  lm_model_info_p7,
  p7_lm_model_info_file
)

# Width-filtered data
write_csv(
  lm_contrasts_p7_wf,
  p7_wf_lm_contrasts_file
)

write_csv(
  lm_vs_control_p7_wf,
  p7_wf_lm_vs_control_file
)

write_csv(
  lm_joint_p7_wf,
  p7_wf_lm_joint_file
)

write_csv(
  lm_emmeans_p7_wf,
  p7_wf_lm_emmeans_file
)

write_csv(
  lm_model_info_p7_wf,
  p7_wf_lm_model_info_file
)

# Copy configuration files used for plotting.
if (file.exists(CONFIG_PATH)) {
  file.copy(
    CONFIG_PATH,
    file.path(PLOT_DATA_DIR, basename(CONFIG_PATH)),
    overwrite = TRUE
  )
}

if (file.exists(CONDITION_DESIGN_PATH)) {
  file.copy(
    CONDITION_DESIGN_PATH,
    file.path(PLOT_DATA_DIR, "condition_design.csv"),
    overwrite = TRUE
  )
}

message(
  "Saved plot data CSV files:\n  ",
  PLOT_DATA_DIR
)

# ============================================
# Save（PNG）
# ============================================

PLOT_OUT_FILE_PNG <- file.path(
  PLOT_OUTPUT_DIR,
  sprintf(
    "ScratchAssay_overview_%s.png",
    RUN_NAME
  )
)

ggsave(
  filename = PLOT_OUT_FILE_PNG,
  plot     = final_plot,
  width    = PLOT_WIDTH_INCH,
  height   = PLOT_HEIGHT_INCH,
  units    = "in",
  dpi      = 300
)

# ============================================
# Save（SVG）
# ============================================

PLOT_OUT_FILE_SVG <- file.path(
  PLOT_OUTPUT_DIR,
  sprintf(
    "ScratchAssay_overview_%s.svg",
    RUN_NAME
  )
)

ggsave(
  filename = PLOT_OUT_FILE_SVG,
  plot     = final_plot,
  width    = PLOT_WIDTH_INCH,
  height   = PLOT_HEIGHT_INCH,
  units    = "in"
)

# ============================================
# Message
# ============================================

message(
  "Saved ScratchAssay plots:\n  ",
  PLOT_OUT_FILE_PNG, "\n  ",
  PLOT_OUT_FILE_SVG
)