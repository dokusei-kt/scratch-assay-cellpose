#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Scratch assay image preparation pipeline

This script performs part of Workflow STEP 1.

Functions:
- Convert multi-page TIFF files to single-page TIFFs
- Apply 90° rotation when specified in target.csv
- Overwrite the original TIFF after creating a backup

Original TIFF files are backed up under:
scratch-assay-data/joined-original90/
"""

import csv
from pathlib import Path
import numpy as np
import tifffile as tiff
import shutil
from datetime import datetime


# =========================
# BASE DIRECTORY
# =========================

BASE_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = BASE_DIR.parent

# =========================
# CURRENT EXPERIMENT
# =========================

EXP_DIR = Path.cwd()

DATA_ROOT = PROJECT_ROOT.parent / "scratch-assay-data"

# =========================
# PATH
# =========================

INPUT_DIR = DATA_ROOT / "joined" / EXP_DIR.name

CSV_FILE = EXP_DIR / "target.csv"

if not INPUT_DIR.exists():
    raise FileNotFoundError(f"INPUT_DIR not found: {INPUT_DIR}")

if not CSV_FILE.exists():
    raise FileNotFoundError(f"target.csv not found: {CSV_FILE}")


# =========================
# CSV
# =========================

def load_rotate_table():

    table = {}

    with open(CSV_FILE, encoding="utf-8-sig") as f:

        reader = csv.DictReader(f)

        for row in reader:

            folder = row["folder"].strip()
            well = row["well"].strip()
            condition = row["condition"].strip()

            rotate = row.get("rotate", "").strip()

            exp_name = EXP_DIR.name

            for time in ["00hr", "48hr"]:

                name = (
                    f"{exp_name}-{well}-{condition}-{time}.tif"
                )

                table[name.lower()] = rotate

    return table

# =========================
# TIFF PROCESSING
# =========================

def fix_tiff(path, rotate_flag):

    print(f"Processing: {path.name}")

    rotated = False

    print("  reading TIFF...")

    with tiff.TiffFile(path) as tif:

        pages = len(tif.pages)

        if pages == 1 and rotate_flag != "90":
            print("SKIP (already fixed)", path.name)
            return

        img = tif.asarray()

    print("  read done")

    if img.ndim == 3:
        img = img[0]
        print("  converted to single page")

    if rotate_flag == "90":
        print("  rotating...")
        img = np.rot90(img, k=-1).copy()
        rotated = True
        print("  rotate done")

# =========================
# BACKUP AND SAVE
# =========================
    backup_path = BACKUP_DIR / path.name

    tmp_path = path.with_suffix(".tmp.tif")

    print("  writing temp TIFF...")
    tiff.imwrite(tmp_path, img)

    print("  moving original to backup...")
    shutil.move(path, backup_path)

    print("  installing fixed TIFF...")
    tmp_path.rename(path)

    print(f"FIX\t{path.name}\trotate={rotated}")


# =========================
# MAIN
# =========================

# =========================
# BACKUP DIR
# =========================
timestamp = datetime.now().strftime("%Y%m%d-%H%M%S")

BACKUP_DIR = (
    DATA_ROOT
    / "joined-original90"
    / EXP_DIR.name
    / timestamp
)
BACKUP_DIR.mkdir(parents=True, exist_ok=True)

# =========================
# PREVENT DOUBLE ROTATION
# =========================

FIX_FLAG = INPUT_DIR / "FIX_DONE.txt"

if FIX_FLAG.exists():

    print("")
    print("====================================")
    print("WARNING")
    print("====================================")
    print("FIX appears to have already been run.")
    print("")
    print("Running again may rotate images twice.")
    print("")
    print(f"Flag file found:\n{FIX_FLAG}")
    print("")

    print("")
    print("Input required. [yes=run again / skip=skip FIX]")
    print("")

    ans = input().strip().lower()

    if ans == "skip":

        print("")
        print("FIX skipped.")
        print("")

        raise SystemExit(0)

    if ans != "yes":

        print("")
        print("Invalid input.")
        print("")

        raise SystemExit(1)

print("Backup directory:", BACKUP_DIR)

def main():

    rotate_table = load_rotate_table()

    files = []

    with open(CSV_FILE, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)

        for r in reader:

            well = r["well"].strip()
            condition = r["condition"].strip()

            exp_name = EXP_DIR.name

            for time in ["00hr", "48hr"]:

                name = (
                    f"{exp_name}-{well}-{condition}-{time}.tif"
                )

                p = INPUT_DIR / name

                if p.exists():
                    files.append(p)
                else:
                    print("SKIP (missing)", name)

    if not files:
        print("No TIFF found.")
        return

    total = len(files)

    for i, tif in enumerate(files, 1):

        print(f"\n[{i}/{total}] START {tif.name}")

        key = tif.name.lower()

        if key not in rotate_table:
            print("SKIP (not in targets)", tif.name)
            continue

        rotate_flag = rotate_table[key]

        fix_tiff(tif, rotate_flag)

        print(f"[{i}/{total}] DONE  {tif.name}")

    with open(FIX_FLAG, "w") as f:
        f.write("FIX completed.\n")

    print("\nDONE")

if __name__ == "__main__":
    main()