#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Generate reduced-size PNG images for manual wound annotation.

This script performs part of Workflow STEP 1.

Input:
  scratch-assay-data/joined/<experiment>/

Output:
  scratch-assay-data/aligned/<experiment>/png/
"""

import os
import re
from pathlib import Path

import numpy as np
import cv2
import tifffile as tiff

# =========================
# BASE DIRECTORY
# =========================
BASE_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = BASE_DIR.parent
WORK_ROOT = PROJECT_ROOT.parent

# =========================
# CURRENT EXPERIMENT
# =========================
EXP_DIR = Path.cwd()
EXP_NAME = EXP_DIR.name

# =========================
# DATA PATH
# =========================
DATA_ROOT = WORK_ROOT / "scratch-assay-data"

INPUT_DIR = DATA_ROOT / "joined" / EXP_NAME
ALIGN_DIR = DATA_ROOT / "aligned" / EXP_NAME
PNG_DIR   = ALIGN_DIR / "png"

# =========================
# ANNOTATION DIR
# =========================
RED_DIR = ALIGN_DIR / "red"
TO_CROP_DIR = RED_DIR / "to_crop"

RED_DIR.mkdir(parents=True, exist_ok=True)
TO_CROP_DIR.mkdir(parents=True, exist_ok=True)

print("")
print("Annotation folders prepared:")
print(RED_DIR)
print(TO_CROP_DIR)
print("")

# =========================
# image resize scale
# =========================
FIXED_SCALE = 0.0625

# =========================
# joined TIFF filename parser
#
# examples:
#   exp20260428-a1-control-00hr.tif
#   exp20260428-a1-control-48hr.tif
# =========================
PAIR_RE = re.compile(
    r'''
    ^
    (?:run\d{8}-)?              
    (exp[0-9A-Za-z]+|(?:no\d+|run\d{8}))  
    -([A-Z0-9]+-[^-]+)          
    -(00hr|48hr)\.tif$
    ''',
    re.IGNORECASE | re.VERBOSE
)

def list_pairs():
    files = [
        f.name for f in INPUT_DIR.glob("*.tif")
    ]

    groups = {}

    for f in files:
        m = PAIR_RE.match(f)
        if not m:
            continue

        exp_or_run, bc, tp = m.groups()
        key = f"{exp_or_run}-{bc}".lower()
        groups.setdefault(key, {})

        groups[key][tp.lower()] = INPUT_DIR / f

    pairs = []

    for key, d in groups.items():

        if "00hr" not in d or "48hr" not in d:
            raise RuntimeError(f"Missing pair for: {key}")

        pairs.append((key, d["00hr"], d["48hr"]))

    return pairs

# ========= FIXED-SCALE RESIZING =========
def resize_fixed(img):
    h, w = img.shape[:2]
    return cv2.resize(
        img,
        (int(w * FIXED_SCALE), int(h * FIXED_SCALE)),
        interpolation=cv2.INTER_AREA
    )

# ========= YELLOW MARKER POSITIONING =========
def generate_marker_positions(h, w, n_markers=40, margin_ratio=0.2):
    """
    Generate distributed L-shaped marker positions within the image,
    leaving margins on all sides according to margin_ratio.
    """
    margin_x = int(w * margin_ratio)
    margin_y = int(h * margin_ratio)

    x_min = margin_x
    x_max = w - margin_x
    y_min = margin_y
    y_max = h - margin_y

    length = max(20, min(w, h) // 18)
    thickness = 5

    x_max -= length + 1
    y_max -= length + 1

    if x_max <= x_min or y_max <= y_min:
        raise ValueError("The image is too small to place yellow markers.")

    pts = []
    min_dist = length * 2
    attempts = 0
    max_attempts = n_markers * 200

    rng = np.random.default_rng(12345)

    while len(pts) < n_markers and attempts < max_attempts:
        attempts += 1
        x = int(rng.integers(x_min, x_max))
        y = int(rng.integers(y_min, y_max))

        if all((x - px) ** 2 + (y - py) ** 2 >= min_dist ** 2 for px, py in pts):
            pts.append((x, y))

    while len(pts) < n_markers:
        pts.append((
            int(rng.integers(x_min, x_max)),
            int(rng.integers(y_min, y_max))
        ))

    return pts, length, thickness

# ========= DRAW YELLOW MARKERS FOR DISPLAY =========
def draw_yellow_markers_display(img, pts, length, thickness):
    yellow = (0, 255, 255)  # BGR
    for (x, y) in pts:
        cv2.line(img, (x, y), (x + length, y), yellow, thickness)
        cv2.line(img, (x, y), (x, y + length), yellow, thickness)
    return img

# ========= CREATE YELLOW MARKER MASK =========
def draw_yellow_mask(h, w, pts, length, thickness):
    mask = np.zeros((h, w), dtype=np.uint8)
    for (x, y) in pts:
        cv2.line(mask, (x, y), (x + length, y), 255, thickness)
        cv2.line(mask, (x, y), (x, y + length), 255, thickness)
    return mask

# ========= MAIN =========
def main():
    PNG_DIR.mkdir(parents=True, exist_ok=True)

    pairs = list_pairs()
    if not pairs:
        print("No complete 00hr/48hr image pairs were found.")
        return

    for key, f00, f48 in pairs:
        print(f"[{key}] Generating annotation PNGs...")

        # ---- 00hr ----
        img00 = tiff.imread(f00)
        small00 = resize_fixed(img00)

        if small00.ndim == 3:
            gray00 = cv2.cvtColor(small00, cv2.COLOR_BGR2GRAY)
        else:
            gray00 = small00

        gray00_3 = cv2.cvtColor(gray00, cv2.COLOR_GRAY2BGR)
        out00 = PNG_DIR / f"{key}-00hr_small_gray.png"
        cv2.imwrite(out00, gray00_3)

        # ---- 48hr ----
        img48 = tiff.imread(f48)
        small48 = resize_fixed(img48)

        # Convert to grayscale for display.
        if small48.ndim == 3:
            gray48 = cv2.cvtColor(small48, cv2.COLOR_BGR2GRAY)
        else:
            gray48 = small48
        gray48 = cv2.cvtColor(gray48, cv2.COLOR_GRAY2BGR)

        # Generate yellow marker positions.
        pts, length, thickness = generate_marker_positions(
            small48.shape[0], small48.shape[1]
        )

        gray48 = draw_yellow_markers_display(
            gray48, pts, length, thickness
        )

        out48 = PNG_DIR / f"{key}-48hr_small_gray_yellow.png"
        cv2.imwrite(out48, gray48)

        yellow_mask = draw_yellow_mask(
            small48.shape[0], small48.shape[1],
            pts, length, thickness
        )
        out_mask = PNG_DIR / f"{key}-48hr_yellow_mask.png"
        cv2.imwrite(out_mask, yellow_mask)

        print(f"  → {out00}")
        print(f"  → {out48}")
        print(f"  → {out_mask}")

    print(
        "\nPNG generation completed.\n"
        "Next step: manually align the 00hr and 48hr images, "
        "draw the red wound guide lines, and save the annotated files "
        "under the red directory."
    )

if __name__ == "__main__":
    main()
