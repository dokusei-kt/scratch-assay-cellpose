# Scratch Assay / Cellpose Analysis Pipeline

## Overview

This repository provides a reproducible image analysis pipeline for scratch assays based on Cellpose.

The pipeline performs image preparation, Cellpose-based segmentation, quality control (QC), and statistical analysis in R. It was developed for quantitative analysis of wound-healing (scratch) assays using whole-well images.

![Overview of the scratch assay analysis workflow](docs/images/scratch_assay_analysis_workflow.png)
---

## Features

- Automatic image preparation
- Cellpose-based cell segmentation
- Slice-based migration quantification
- Manual quality control (QC)
- Statistical analysis using linear models and estimated marginal means (R)
- Publication-ready figures and summary tables

---

## Workflow

```
The workflow accepts either tiled microscope images or pre-stitched whole-well TIFF images.

1. Image preparation
2. Manual wound annotation
3. Crop, Cellpose segmentation, and quality control
4. Statistical analysis in R
```

---

## Repository structure

```text
Repository/
├── scratch-assay-cellpose/
│   ├── scripts/              Python and R analysis scripts
│   └── imagej_macros/        ImageJ macros for stitching tiled images
├── scratch-assay-data/       Example input images and generated analysis data
└── docs/                     User manual and configuration templates
```

---

## Quick start

1. Install the required software.
2. Clone this repository.
3. Follow the instructions in:

```
docs/MANUAL.md
```

---

## Installation

### Software requirements

The pipeline was tested with the following environment:

- Windows 11
- Python 3.11
- NVIDIA GeForce RTX 5060 Ti
- CUDA 12.8
- Cellpose 4.1.1
- PyTorch 2.11.0
- Fiji(ImageJ) (required only for image preparation)

Create a Python 3.11 environment and install Cellpose.

```bash
conda create -n cellpose python=3.11
conda activate cellpose
pip install cellpose
```

Additional Python packages used by this pipeline include:

```bash
pip install tifffile matplotlib
```

---

## Example data

## Example data

A minimal example dataset is provided for testing the pipeline from **Option B (Whole-well TIFF images)**.

The dataset contains cropped whole-well TIFF images extracted from a larger experiment, allowing users to test the workflow from image preparation through Cellpose segmentation and quality control.

```text
scratch-assay-data/
└── joined/
    └── exp20260727/
```
---

## Citation

If you use this pipeline, please cite the associated manuscript:
> Kimura T., et al.
> Manuscript under review.

---

## License

This project is released under the MIT License.


---

## Contact

Questions, bug reports, and feature requests are welcome via GitHub Issues.