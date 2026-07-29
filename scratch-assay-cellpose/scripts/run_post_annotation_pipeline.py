#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Run the post-annotation processing pipeline.

This pipeline performs the following steps:

1. Crop wound ROIs from manually annotated PNG images.
2. Run Cellpose segmentation.
3. Generate QC overview images.

The pipeline supports restart from completed steps using
checkpoint files.
"""

from pathlib import Path
import subprocess
from datetime import datetime
import os
import time

# =========================================================
# BASE DIRECTORY
# =========================================================
BASE_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = BASE_DIR.parent

# =========================================================
# CURRENT EXPERIMENT
# =========================================================
EXP_DIR = Path.cwd()
EXP_NAME = EXP_DIR.name

DATA_ROOT = EXP_DIR.parent.parent

CROPPED_DIR = (
    DATA_ROOT
    / "cropped"
)

CELLPOSE_RESULT_DIR = (
    DATA_ROOT
    / "cellpose_result"
    / EXP_NAME
)

# =========================================================
# STATUS / DONE FLAGS
# =========================================================
RUNNING_FLAG = DATA_ROOT / f"RUNNING_{EXP_NAME}.txt"
ERROR_FLAG = DATA_ROOT / f"PIPELINE_ERROR_{EXP_NAME}.txt"

CROP_DONE = EXP_DIR / "CROP_DONE.txt"
CELLPOSE_DONE = EXP_DIR / "CELLPOSE_DONE.txt"
QC_OVERVIEW_IMAGES_DONE = EXP_DIR / "QC_OVERVIEW_IMAGES_DONE.txt"

# =========================================================
# LOG
# =========================================================
LOG_DIR = DATA_ROOT / "analysis_logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)

LOG_FILE = LOG_DIR / f"after_annotation_pipeline_{datetime.now():%Y%m%d_%H%M%S}.log"

# =========================================================
# FLAG HELPERS
# =========================================================
def write_running_flag(step_name):
    with open(RUNNING_FLAG, "w", encoding="utf-8") as f:
        f.write(
            f"PIPELINE RUNNING\n"
            f"Experiment: {EXP_NAME}\n"
            f"Step: {step_name}\n"
            f"Started: {datetime.now()}\n"
        )

def write_done_flag(flag_path, label):
    with open(flag_path, "w", encoding="utf-8") as f:
        f.write(
            f"{label} DONE\n"
            f"Completed: {datetime.now()}\n"
        )

def remove_flag(flag_path):
    if flag_path.exists():
        flag_path.unlink()

# =========================================================
# WAIT FOR GPU
# =========================================================
def wait_for_gpu():

    while True:

        running_flags = list(
            DATA_ROOT.glob("RUNNING_*.txt")
        )

        running_flags = [
            p for p in running_flags
            if p.name != RUNNING_FLAG.name
        ]

        if len(running_flags) == 0:
            return

        print(
            "\n[WAITING] Another pipeline is running:"
        )

        for p in running_flags:

            print(f"  - {p.name}")

            log(
                f"WAITING GPU: {p.name}"
            )

        print("Sleeping 10 min...\n")

        time.sleep(600)

# =========================================================
# SCRIPTS
# =========================================================
CROP_SCRIPT = BASE_DIR / "crop_from_red_png.py"
CELLPOSE_SCRIPT = BASE_DIR / "scratch_assay_cellpose_batch.py"
QC_SCRIPT = BASE_DIR / "make_cellpose_qc_overview.py"

# =========================================================
# LOG FUNCTION
# =========================================================
def log(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    line = f"{timestamp} {msg}"
    print(line)
    with open(LOG_FILE, "a", encoding="utf-8") as f:
        f.write(line + "\n")


# =========================================================
# RUN PYTHON SCRIPT
# =========================================================
def run_python(script):
    log(f"RUN {script.name}")

    p = subprocess.Popen(
        ["python", str(script)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True
    )

    for line in p.stdout:
        print(line, end="")

        with open(LOG_FILE, "a", encoding="utf-8") as f:
            f.write(line)

    p.wait()

    if p.returncode != 0:
        raise subprocess.CalledProcessError(p.returncode, script)

    log(f"OK {script.name}")


# =========================================================
# RUN R SCRIPT
# =========================================================
def run_r(script):
    log(f"RUN {script.name}")

    p = subprocess.Popen(
        ["Rscript", str(script)],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True
    )

    for line in p.stdout:
        print(line, end="")

        with open(LOG_FILE, "a", encoding="utf-8") as f:
            f.write(line)

    p.wait()

    if p.returncode != 0:
        raise subprocess.CalledProcessError(p.returncode, script)

    log(f"OK {script.name}")

# =========================================================
# MAIN
# =========================================================
def main():

    with open(LOG_FILE, "w", encoding="utf-8") as f:
        f.write(f"AFTER ANNOTATION PIPELINE START\n")
        f.write(f"EXPERIMENT: {EXP_NAME}\n\n")

    log(f"EXPERIMENT = {EXP_NAME}")

    wait_for_gpu()

    # -----------------------------------------------------
    # Update pipeline status flags.
    # -----------------------------------------------------
    remove_flag(ERROR_FLAG)

    write_running_flag("PIPELINE_START")

    try:

        # =====================================================
        # crop ROI from red annotation
        # =====================================================
        if CROP_DONE.exists():

            log("CROP already completed -> SKIP")

        else:

            write_running_flag("CROP")

            log("crop_from_red_png START")

            run_python(CROP_SCRIPT)

            write_done_flag(
                CROP_DONE,
                "CROP"
            )

            log("crop_from_red_png DONE")

        # =====================================================
        # Cellpose
        # =====================================================
        if CELLPOSE_DONE.exists():

            log("CELLPOSE already completed -> SKIP")

        else:

            write_running_flag("CELLPOSE")

            log("CELLPOSE START")

            os.chdir(EXP_DIR)

            run_python(CELLPOSE_SCRIPT)

            write_done_flag(
                CELLPOSE_DONE,
                "CELLPOSE"
            )

            log("CELLPOSE DONE")

        # =====================================================
        # QC overview image generation
        # =====================================================
        if QC_OVERVIEW_IMAGES_DONE.exists():

            log("QC overview images already generated -> SKIP")

        else:

            write_running_flag("QC overview image generation")

            log("QC overview image generation START")

            os.chdir(EXP_DIR)

            run_python(QC_SCRIPT)

            write_done_flag(
                QC_OVERVIEW_IMAGES_DONE,
                "QC OVERVIEW IMAGES"
            )

            log("QC overview image generation DONE")

        # =====================================================
        log("PIPELINE COMPLETED")

    except Exception as e:

        with open(ERROR_FLAG, "w", encoding="utf-8") as f:
            f.write(
                f"PIPELINE ERROR\n"
                f"Experiment: {EXP_NAME}\n"
                f"Time: {datetime.now()}\n\n"
                f"{str(e)}\n"
            )

        raise

    finally:

        remove_flag(RUNNING_FLAG)

# =========================================================

if __name__ == "__main__":
    main()