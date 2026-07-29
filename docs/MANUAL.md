# Scratch Assay / Cellpose Analysis Pipeline
## User Manual

This manual describes how to perform scratch assay image analysis using the provided Python and R scripts.

---

# 1. Overview

The analysis workflow consists of four major steps.

1. Image preparation
2. Manual wound annotation
3. Crop, Cellpose segmentation, and quality control
4. Statistical analysis in R

---

# 2. Workflow

This pipeline supports two alternative input formats.

## Option A. Keyence BZ-X800 tiled images

Input:

```text
scratch-assay-data/
└── raw/
    └── exp20260727/
        ├── 00hr/
        │   ├── XY01/
        │   ├── XY02/
        │   └── ...
        ├── 48hr/
        │   ├── XY01/
        │   ├── XY02/
        │   └── ...
        └── target.csv
```
The 00hr and 48hr directories contain one subfolder for each acquired field (e.g., XY01, XY02, …). Each subfolder contains the tiled images that are stitched into whole-well TIFF images during STEP 1.

---

## target.csv

The `target.csv` file specifies the wells to be analyzed.

Example

```text
folder,well,condition,rotate
XY01,A1,sample,90
```

Only wells listed in `target.csv` are processed.
The rotate column specifies the rotation angle (in degrees) applied to each whole-well TIFF image before downstream analysis so that the wound is oriented vertically. Use 0 if no rotation is required.

---

Change to the experiment directory:

```bash
cd scratch-assay-data/raw/exp20260727
```

Then run:

```bash
python ../../../scratch-assay-cellpose/scripts/run_scratch_image_preparation_pipeline.py
```

This step

- stitches tiled microscope images into whole-well TIFF images,
- rotates the whole-well TIFF images according to `target.csv` (if required),
- generates PNG images for manual wound annotation.

The generated files are saved to:

```text
scratch-assay-data/
├── joined/
│   └── exp20260727/
└── aligned/
    └── exp20260727/
        └── png/
```

---

### Option B. Whole-well TIFF images

If whole-well TIFF images are already available, prepare the following directory structure.

```text
scratch-assay-data/
└── joined/
    └── exp20260727/
        ├── exp20260727-a1-sample-00hr.tif
        └── exp20260727-a1-sample-48hr.tif
```
Whole-well TIFF images should be oriented so that the wound is vertical. If necessary, rotate the images before proceeding with the analysis.

### File naming

Whole-well TIFF images should follow this naming convention.

```text
<experiment>-<well>-<condition>-00hr.tif
<experiment>-<well>-<condition>-48hr.tif
```

Example:

```text
exp20260727-a1-sample-00hr.tif
exp20260727-a1-sample-48hr.tif
```

Change to the experiment directory:

```bash
cd scratch-assay-data/joined/exp20260727
```

Then run:

```bash
python ../../../scratch-assay-cellpose/scripts/generate_small_pngs.py
```

This step generates PNG images for manual wound annotation in

```text
scratch-assay-data/
└── aligned/
    └── exp20260727/
        └── png/
```

---

## STEP 2. Manual wound annotation

For each well,

1. Open the 00 hr and 48 hr PNG images in

   ```text
   scratch-assay-data/aligned/exp20260727/png/
   ```

   as separate layers in GIMP.

2. Keep the 00 hr image fixed and align only the 48 hr image.

3. Draw one vertical red guide line through the center of each wound on a transparent layer.

4. Export the PNG images with the red guide lines to

   ```text
   scratch-assay-data/aligned/exp20260727/red/
   ```

These red guide lines define the cropping positions used in the next step.

### File naming

When exporting the annotated PNG images, append the following suffix according to the number of red guide lines.

| Number of guide lines | File name suffix |
|-----------------------:|------------------|
| 1 | `-red1.png` |
| 2 | `-red2.png` |
| 3 | `-red3.png` (**recommended**) or `-red.png` |

Example (three guide lines):

```text
exp20260727-a1-sample-00hr-red3.png
exp20260727-a1-sample-48hr-red3.png
```

> **Notes**
>
> - The 48 hr PNG images already contain yellow reference markers generated during image preparation. These markers are used by the downstream Python scripts to calculate the alignment offset. Do not modify or remove them.
> - Up to three wounds per well are supported. Draw one vertical red guide line through the center of each wound.
> - Keep the original base file names and append the suffix shown above.

---

## STEP 3. Crop, Cellpose segmentation, and quality control

Run the following command from:

```bash
cd scratch-assay-data/joined/exp20260727
```

```bash
python ../../../scratch-assay-cellpose/scripts/run_post_annotation_pipeline.py
```

This step automatically performs

- image cropping,
- Cellpose segmentation,
- migrated area measurement,
- generation of quality-control images.

The analysis results are saved to:

```text
scratch-assay-data/
└── cellpose_result/
    └── exp20260727/
        ├── exp20260727-a1-sample-ROI01/
        ├── exp20260727-a1-sample-ROI02/   (if applicable)
        ├── exp20260727-a1-sample-ROI03/   (if applicable)
        ├── QC_candidates_48hr_overlay/
        ├── QC_rejected_48hr_overlay/
        └── ScratchAssay_Cellpose_Result_QC_png_overview/
```

One analysis folder is created for each annotated wound (ROI). Each ROI folder contains the Cellpose segmentation results for all analysis slices.

`QC_candidates_48hr_overlay` contains slice-level overlay images, whereas `ScratchAssay_Cellpose_Result_QC_png_overview` contains overview images combining all slices within each ROI.

### Quality control

Review the overlay images in:

```text
scratch-assay-data/cellpose_result/exp20260727/QC_candidates_48hr_overlay/
```

Each image shows the Cellpose segmentation result for an individual analysis slice.

The following folder contains overview PNG images in which the results from all slices within each ROI are combined:

```text
scratch-assay-data/cellpose_result/exp20260727/ScratchAssay_Cellpose_Result_QC_png_overview/
```

These overview images can be used to assess the segmentation results across the entire ROI.

If a segmentation result is not suitable for analysis, move the corresponding image from:

```text
QC_candidates_48hr_overlay/
```

to:

```text
QC_rejected_48hr_overlay/
```

Moving an overlay image to `QC_rejected_48hr_overlay` marks the corresponding analysis slice for exclusion from the statistical analysis.

---

## STEP 4. Statistical analysis

Open R or RStudio and use the following directory as the working directory:

```text
scratch-assay-data/
└── cellpose_result/
    └── exp20260727/
```

The experiment directory may contain the following optional configuration files:

- `analysis_config.csv` – customizes the numerical settings for the R analysis.
- `condition_design.csv` – specifies the display order, labels, and colors of experimental conditions.

If these files are not present, the default settings are used.

Template files are available in the `docs/` directory:

- `docs/analysis_config_template.csv`
- `docs/condition_design_template.csv`

Copy them to the experiment directory as `analysis_config.csv` and/or `condition_design.csv`, then edit the values as needed.

Then run:

```r
source("../../../scratch-assay-cellpose/scripts/scratch_assay_step4_analysis_pipeline.R")
```

This step

- summarizes migration measurements,
- excludes images placed in `QC_rejected_48hr_overlay`,
- generates figures,
- performs statistical analysis,
- exports result tables and figures.

### Calculation and statistical model

For each analysis slice, the migrated cell area is normalized by the analysis height:

```text
Mi = migrated area / analysis height
```

Because migration measurements can be affected by the initial wound width, the statistical analysis adjusts for wound-width variation using the following linear model:

```text
migrated_per_height ~ width_c + condition
```

For analyses containing only one condition, the model is:

```text
migrated_per_height ~ width_c
```

The relative migration index (RMI) is provided for visualization. Statistical significance is determined from the linear model, not from the RMI values alone.

### Interpreting the results

The RMI plots are intended for visualization only. Statistical significance is evaluated using a linear model that adjusts for initial wound-width variation.

- Two conditions: model-adjusted treatment effect, 95% confidence interval, and p-value are reported.
- Three or more conditions: use the Tukey-adjusted pairwise comparison table and grouping letters to compare conditions.
