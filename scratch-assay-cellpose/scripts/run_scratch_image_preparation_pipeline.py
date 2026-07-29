#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Scratch assay image preparation pipeline

Workflow STEP 1:
- Stitch Keyence tiles (Fiji)
- Prepare joined TIFFs
- Generate PNG images for manual annotation

Log files are saved to:
scratch-assay-data/analysis_logs/
"""

import subprocess
import csv
from pathlib import Path
from datetime import datetime

# =========================================================
# BASE DIRECTORY
# =========================================================
BASE_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = BASE_DIR.parent

# =========================================================
# CURRENT EXPERIMENT DIRECTORY
# =========================================================
EXP_DIR = Path.cwd()
EXP_NAME = EXP_DIR.name

# =========================================================
# FLAG FILES
# =========================================================
STEP1_DONE = EXP_DIR / "STEP1_IMAGE_PREP_DONE.txt"

# =========================================================
# PATH
# =========================================================
CSV_FILE = EXP_DIR / "target.csv"

DATA_ROOT = EXP_DIR.parent.parent

LOG_DIR = DATA_ROOT / "analysis_logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)

STITCH_SCRIPT = BASE_DIR / "run_fiji_stitch_batch.py"
FIX_SCRIPT = BASE_DIR / "fix_joined_tiff.py"
PNG_SCRIPT = BASE_DIR / "generate_small_pngs.py"

LOG_FILE = LOG_DIR / f"scratch_pipeline_{datetime.now():%Y%m%d_%H%M%S}.log"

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
# DONE FLAG
# =========================================================
def write_done_flag(flag_path, label):

    with open(flag_path, "w", encoding="utf-8") as f:

        f.write(
            f"{label} DONE\n"
            f"Completed: {datetime.now()}\n"
        )

# =========================================================
# CREATE TEMP INVENTORY (for generate_small_pngs)
# =========================================================
def load_failed_stitch_keys(joined_dir):

    failed_csv = joined_dir / "_failed_stitch_targets.csv"
    failed_keys = set()

    if not failed_csv.exists():
        return failed_keys

    with open(failed_csv, encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        for r in reader:
            key = (r.get("key") or "").strip()
            if key:
                failed_keys.add(key)

    return failed_keys


# =========================================================
# CREATE TEMP INVENTORY (for generate_small_pngs)
# =========================================================
def create_targets_inventory():

    import datetime

    input_dir = PROJECT_ROOT.parent / "scratch-assay-data" / "joined" / EXP_DIR.name

    out_csv = input_dir / "_generate_targets_inventory.csv"

    rows = []
    failed_keys = load_failed_stitch_keys(input_dir)

    with open(CSV_FILE, encoding="utf-8-sig") as f:

        reader = csv.DictReader(f)

        for r in reader:

            well = r["well"].strip()
            condition = r["condition"].strip()

            exp_name = EXP_DIR.name
            key = f"{exp_name}-{well}-{condition}"

            name_00 = f"{key}-00hr.tif"
            name_48 = f"{key}-48hr.tif"
            p_00 = input_dir / name_00
            p_48 = input_dir / name_48

            # If one time point failed during stitching, exclude the whole pair.
            # Downstream PNG generation requires 00hr/48hr pairs.
            if key in failed_keys:
                log(f"SKIP PAIR (failed stitch) {key}")
                continue

            # Do not add orphan 00hr or 48hr images. If either side is missing,
            # skip the whole pair to avoid Missing pair errors downstream.
            missing = []
            if not p_00.exists():
                missing.append(name_00)
            if not p_48.exists():
                missing.append(name_48)

            if missing:
                for name in missing:
                    log(f"SKIP (missing joined tiff) {name}")
                log(f"SKIP PAIR (incomplete pair) {key}")
                continue

            for name, p in [(name_00, p_00), (name_48, p_48)]:
                stat = p.stat()

                rows.append([
                    name,
                    str(p),
                    ".tif",
                    stat.st_size,
                    datetime.datetime.fromtimestamp(stat.st_ctime),
                    datetime.datetime.fromtimestamp(stat.st_mtime),
                    "yes"
                ])

    with open(out_csv, "w", newline="", encoding="utf-8") as f:

        writer = csv.writer(f)

        writer.writerow([
            "Name",
            "FullName",
            "Extension",
            "Length",
            "CreationTime",
            "LastWriteTime",
            "Convert"
        ])

        writer.writerows(rows)

    log("TEMP INVENTORY CREATED")

    return out_csv

# =========================================================
# EXPECTED TIFF
# =========================================================
def print_expected_tiff():

    print("\nPIPELINE START")
    print(f"CSV: {CSV_FILE.name}\n")

    print("EXPECTED TIFF")

    exp_name = EXP_DIR.name

    with open(CSV_FILE, encoding="utf-8-sig") as f:

        reader = csv.DictReader(f)

        for row in reader:

            well = row["well"].strip()
            condition = row["condition"].strip()

            name_00 = (
                f"{exp_name}-{well}-{condition}-00hr.tif"
            )

            name_48 = (
                f"{exp_name}-{well}-{condition}-48hr.tif"
            )

            print(name_00)
            print(name_48)

            with open(LOG_FILE, "a", encoding="utf-8") as logf:

                logf.write(name_00 + "\n")
                logf.write(name_48 + "\n")

    print("")


# =========================================================
# RUN SCRIPT
# =========================================================
def run_script(script):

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

# =========================================================
# MAIN
# =========================================================
def main():

    # remove leftover temporary inventory
    temp_inventory = (
        PROJECT_ROOT.parent
        / "scratch-assay-data"
        / "joined"
        / EXP_DIR.name
        / "_generate_targets_inventory.csv"
    )
    if temp_inventory.exists():
        temp_inventory.unlink()

    # --- header ---
    with open(LOG_FILE, "w", encoding="utf-8") as f:
        f.write("PIPELINE START\n")
        f.write(f"CSV: {CSV_FILE.name}\n\n")

    print_expected_tiff()

    temp_inventory = None

    try:

        # =====================================================
        # STEP0-1 stitching
        # =====================================================
        log("STITCH START")
        run_script(STITCH_SCRIPT)
        log("STITCH OK")


        # =====================================================
        # STEP0-2 fix tiff
        # =====================================================
        log("FIX START")
        run_script(FIX_SCRIPT)
        log("FIX OK")


        # =====================================================
        # STEP0-3 create temp inventory
        # =====================================================
        log("INVENTORY START")
        temp_inventory = create_targets_inventory()
        log("INVENTORY OK")


        # =====================================================
        # STEP1 png
        # =====================================================
        log("PNG START")
        run_script(PNG_SCRIPT)
        log("PNG OK")

        write_done_flag(
            STEP1_DONE,
            "STEP1 IMAGE PREP"
        )

        log("PIPELINE COMPLETED")


    finally:

        # inventory cleanup
        if temp_inventory is not None and temp_inventory.exists():
            temp_inventory.unlink()
            log("TEMP INVENTORY REMOVED")


# =========================================================

if __name__ == "__main__":
    main()