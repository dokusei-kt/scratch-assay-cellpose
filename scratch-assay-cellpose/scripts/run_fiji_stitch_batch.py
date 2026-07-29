#!/usr/bin/env python
# -*- coding: utf-8 -*-

import csv
import re
import shutil
import subprocess
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path
from datetime import datetime

# =========================
# BASE DIRECTORY
# =========================
BASE_DIR = Path(__file__).resolve().parent
REPO_ROOT = BASE_DIR.parent
WORK_ROOT = REPO_ROOT.parent

# =========================
# DATA ROOT
# =========================
DATA_ROOT = WORK_ROOT / "scratch-assay-data"
RAW_ROOT = DATA_ROOT / "raw"

# =========================
# EXPERIMENT DIRECTORY
# =========================
EXP_DIR = Path.cwd()

# =========================
# INPUT
# =========================
CSV_FILE = EXP_DIR / "target.csv"
BZ_ROOT = EXP_DIR

# =========================
# OUTPUT
# =========================
JOINED_ROOT = DATA_ROOT / "joined"
OUT_DIR = JOINED_ROOT / EXP_DIR.name

# failed / skipped stitching outputs are moved here
FAILED_ROOT = DATA_ROOT / "joined-failed"
FAILED_DIR = FAILED_ROOT / EXP_DIR.name / datetime.now().strftime("%Y%m%d-%H%M%S")
FAILED_CSV = OUT_DIR / "_failed_stitch_targets.csv"

# =========================
# IMAGEJ / FIJI
# =========================
FIJI_EXE = Path(r"C:\Tools\Fiji\fiji-windows-x64.exe")
MACRO = REPO_ROOT / "imagej_macros" / "stitch_one_xy.ijm"

# =========================
# TEMP
# =========================
STAGE_ROOT = BASE_DIR / "_fiji_stage"

# =========================
# OPTION
# =========================
RESTORE_TILE_PREFIX = True

# =========================
# CREATE DIR
# =========================
OUT_DIR.mkdir(parents=True, exist_ok=True)
STAGE_ROOT.mkdir(parents=True, exist_ok=True)

# =========================================================
# GCI FILE
# =========================================================
def read_grid(gci_path: Path) -> tuple[int, int]:
    with zipfile.ZipFile(gci_path, "r") as zf:
        xml_bytes = zf.read("GroupFileProperty/ImageJoint/properties.xml")

    root = ET.fromstring(xml_bytes)

    rows = int(root.findtext("Row"))
    cols = int(root.findtext("Column"))

    # Fiji は grid_size_x = 列数, grid_size_y = 行数
    return cols, rows

# =========================================================
# FILE DISCOVERY
# =========================================================

NUM_RE = re.compile(r"_(\d{5})_Z001_CH4\.jpg$", re.IGNORECASE)


def collect_tile_map(input_dir: Path) -> dict[int, Path]:
    """
    Support both original image filename formats:

    位相差_XY01_00001_Z001_CH4.jpg
    tile_XY01_00001_Z001_CH4.jpg
    """
    mapping: dict[int, Path] = {}

    for p in input_dir.glob("*.jpg"):
        m = NUM_RE.search(p.name)
        if not m:
            continue
        n = int(m.group(1))
        mapping[n] = p

    if not mapping:
        raise RuntimeError(f"No tile jpg found in: {input_dir}")

    return mapping

# =========================================================
# SNAKE -> ROW-BY-ROW
# =========================================================

def snake_original_index(row0: int, col0: int, cols: int) -> int:
    """
    Return the original KEYENCE tile index (1-based)
    from 0-based row and column indices using
    KEYENCE snake order.

    Even rows: left to right
    Odd rows: right to left
    """
    if row0 % 2 == 0:
        return row0 * cols + col0 + 1
    else:
        return (row0 + 1) * cols - col0


def linear_index(row0: int, col0: int, cols: int) -> int:
    """
    Return the row-by-row tile index (1-based)
    used by Fiji.
    """
    return row0 * cols + col0 + 1


def make_fiji_stage_folder(
    input_dir: Path,
    xy: str,
    grid_x: int,
    grid_y: int,
) -> Path:
    """
    Create a temporary ASCII-named folder containing the original
    KEYENCE images rearranged from snake order to row-by-row order
    for Fiji.

    The original image files are not modified.
    """
    tile_map = collect_tile_map(input_dir)

    stage_dir = STAGE_ROOT / f"{input_dir.parent.name}_{xy}"
    if stage_dir.exists():
        shutil.rmtree(stage_dir)
    stage_dir.mkdir(parents=True, exist_ok=True)

    for r in range(grid_y):
        for c in range(grid_x):
            orig_n = snake_original_index(r, c, grid_x)
            lin_n = linear_index(r, c, grid_x)

            if orig_n not in tile_map:
                raise RuntimeError(
                    f"Missing source tile number {orig_n:05d} in {input_dir}"
                )

            src = tile_map[orig_n]
            dst = stage_dir / f"tile_{xy}_{lin_n:05d}_Z001_CH4.jpg"

            # Copy files instead of using hard links for better cross-platform compatibility
            shutil.copy2(src, dst)

    return stage_dir


# =========================================================
# OPTIONAL RESTORE
# =========================================================

def restore_tile_prefix(input_dir: Path) -> None:
    """
    Restore any original image filenames that were manually renamed
    from '位相差_' to 'tile_' back to '位相差_' after processing.
    """
    for p in input_dir.glob("tile_*.jpg"):
        new_name = p.name.replace("tile_", "位相差_", 1)
        dst = p.with_name(new_name)
        if dst.exists():
            continue
        p.rename(dst)


# =========================================================
# FIJI
# =========================================================

def run_fiji(
    stage_dir: Path,
    pattern: str,
    grid_x: int,
    grid_y: int,
    output_tif: Path,
    rotate: str,
) -> str:
    arg = "|".join([
        str(stage_dir),
        pattern,
        str(grid_x),
        str(grid_y),
        str(output_tif),
        str(rotate),
    ])

    cmd = [
        str(FIJI_EXE),
        "--headless",
        "-macro",
        str(MACRO),
        arg,
    ]

    # Fiji may return exit code 0 even when the stitching plugin prints
    # ERROR / UnknownFormatException and aborts. Therefore, capture the
    # console output and inspect it explicitly.
    p = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        errors="replace",
    )

    log_text = p.stdout or ""
    if log_text:
        print(log_text, end="" if log_text.endswith("\n") else "\n")

    if p.returncode != 0:
        raise subprocess.CalledProcessError(p.returncode, cmd, output=log_text)

    return log_text


FIJI_ERROR_PATTERNS = [
    "ERROR:",
    "Cannot open file",
    "UnknownFormatException",
    "Error during tile discovery",
    "Exception",
    "OutOfMemory",
    "Java heap space",
]


def fiji_log_has_error(log_text: str) -> bool:
    return any(pat in log_text for pat in FIJI_ERROR_PATTERNS)


def short_failure_reason(log_text: str) -> str:
    """Return the most informative Fiji error line, if available."""
    for line in log_text.splitlines():
        if any(pat in line for pat in FIJI_ERROR_PATTERNS):
            return line.strip()
    return "Fiji failed or output TIFF was not created."


def move_failed_output(output_tif: Path) -> Path | None:
    """Move unreliable output TIFF away from joined/ so downstream steps cannot use it."""
    if not output_tif.exists():
        return None

    FAILED_DIR.mkdir(parents=True, exist_ok=True)
    dst = FAILED_DIR / output_tif.name

    # Avoid overwriting if the same name is moved more than once.
    if dst.exists():
        stem = output_tif.stem
        suffix = output_tif.suffix
        i = 2
        while True:
            candidate = FAILED_DIR / f"{stem}_failed{i}{suffix}"
            if not candidate.exists():
                dst = candidate
                break
            i += 1

    shutil.move(str(output_tif), str(dst))
    return dst


def append_failed_target(
    *,
    exp_name: str,
    well: str,
    condition: str,
    time: str,
    folder: str,
    input_dir: Path,
    output_tif: Path,
    reason: str,
    moved_to: Path | None,
) -> None:
    new_file = not FAILED_CSV.exists()
    with open(FAILED_CSV, "a", encoding="utf-8", newline="") as f:
        writer = csv.writer(f)
        if new_file:
            writer.writerow([
                "key",
                "time",
                "folder",
                "input_dir",
                "output_tif",
                "reason",
                "moved_to",
            ])
        writer.writerow([
            f"{exp_name}-{well}-{condition}",
            time,
            folder,
            str(input_dir),
            str(output_tif),
            reason,
            "" if moved_to is None else str(moved_to),
        ])


def ask_failure_action(output_tif: Path, reason: str) -> str:
    print("\n====================================")
    print("STITCH FAILED")
    print("====================================")
    print("Target:")
    print(f"  {output_tif}")
    print("Reason:")
    print(f"  {reason}")
    print("")
    print("Choose:")
    print("  stop = stop the pipeline now and fix the raw images")
    print("  skip = move unreliable output aside and continue")
    print("")

    ans = input("Input required. [stop=stop / skip=skip failed set] ").strip().lower()
    if ans in {"skip", "s"}:
        return "skip"
    return "stop"


# =========================================================
# MAIN
# =========================================================

def main() -> None:
    if not CSV_FILE.exists():
        raise FileNotFoundError(f"CSV not found: {CSV_FILE}")
    if not FIJI_EXE.exists():
        raise FileNotFoundError(f"Fiji exe not found: {FIJI_EXE}")
    if not MACRO.exists():
        raise FileNotFoundError(f"Macro not found: {MACRO}")

    # Start each stitching run with a fresh failure list.
    if FAILED_CSV.exists():
        FAILED_CSV.unlink()

    with open(CSV_FILE, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)

        for row in reader:
            folder = row["folder"].strip()
            well = row["well"].strip()
            condition = row["condition"].strip()
            rotate = row["rotate"].strip()

            exp_name = EXP_DIR.name

            for time in ["00hr", "48hr"]:

                input_dir = BZ_ROOT / time / folder

                output_tif = (
                    OUT_DIR
                    / f"{exp_name}-{well}-{condition}-{time}.tif"
                )

                # -----------------------------------------------------
                # skip if joined TIFF already exists
                # -----------------------------------------------------
                if output_tif.exists():
                    print(f"SKIP (joined exists): {output_tif}")
                    continue

                # -----------------------------------------------------
                # skip if input directory missing
                # -----------------------------------------------------
                if not input_dir.exists():
                    print(f"SKIP (input dir missing): {input_dir}")
                    continue

                gci_files = list(input_dir.glob("*.gci"))

                if len(gci_files) != 1:
                    print(f"SKIP (gci count != 1): {input_dir}")
                    continue

                gci = gci_files[0]

                # -----------------------------------------------------
                # skip if gci missing
                # -----------------------------------------------------
                if not gci.exists():
                    print(f"SKIP (gci missing): {gci}")
                    continue

                grid_x, grid_y = read_grid(gci)

                print(f"GRID: {grid_x} x {grid_y}  ({grid_x*grid_y} tiles)")

                stage_dir = make_fiji_stage_folder(
                    input_dir=input_dir,
                    xy=folder,
                    grid_x=grid_x,
                    grid_y=grid_y,
                )

                pattern = f"tile_{folder}_{{iiiii}}_Z001_CH4.jpg"

                print("====================================================")
                print("INPUT   :", input_dir)
                print("STAGE   :", stage_dir)
                print("GRID    :", grid_x, grid_y)
                print("PATTERN :", pattern)
                print("OUTPUT  :", output_tif)

                try:

                    fiji_log = run_fiji(
                        stage_dir=stage_dir,
                        pattern=pattern,
                        grid_x=grid_x,
                        grid_y=grid_y,
                        output_tif=output_tif,
                        rotate=rotate,
                    )

                    has_error = fiji_log_has_error(fiji_log)
                    output_missing = not output_tif.exists()

                    if has_error or output_missing:
                        reason = short_failure_reason(fiji_log)
                        if output_missing:
                            reason = reason + " / Output TIFF is missing."

                        moved_to = move_failed_output(output_tif)
                        append_failed_target(
                            exp_name=exp_name,
                            well=well,
                            condition=condition,
                            time=time,
                            folder=folder,
                            input_dir=input_dir,
                            output_tif=output_tif,
                            reason=reason,
                            moved_to=moved_to,
                        )

                        action = ask_failure_action(output_tif, reason)
                        if action == "skip":
                            print("SKIP FAILED TARGET:", output_tif)
                            if moved_to is not None:
                                print("MOVED FAILED OUTPUT TO:", moved_to)
                            continue

                        raise RuntimeError(
                            f"STITCH FAILED: {output_tif}\n"
                            f"Reason: {reason}"
                        )

                    print("DONE    :", output_tif)

                finally:

                    shutil.rmtree(stage_dir, ignore_errors=True)

                if RESTORE_TILE_PREFIX:
                    restore_tile_prefix(input_dir)

    print("ALL DONE")


if __name__ == "__main__":
    main()