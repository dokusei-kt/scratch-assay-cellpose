#!/usr/bin/env python
# -*- coding: utf-8 -*-

#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Crop wound regions from manually annotated PNG images.

This script is used by the post-annotation processing pipeline.

It detects red wound guide lines, corrects the 48hr image position
using yellow alignment markers, extracts wound ROIs, and divides
each ROI into analysis slices.
"""

import os
import re
import csv
from datetime import datetime
from pathlib import Path
from shutil import move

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
# DATA ROOT
# =========================
DATA_ROOT = WORK_ROOT / "scratch-assay-data"

# =========================
# PATH
# =========================
INPUT_DIR = DATA_ROOT / "joined" / EXP_NAME
ALIGN_DIR = DATA_ROOT / "aligned" / EXP_NAME
RED_DIR = ALIGN_DIR / "red" / "to_crop"
PNG_DIR = ALIGN_DIR / "png"
OUT_DIR = DATA_ROOT / "cropped" / EXP_NAME
RED_DONE_DIR = ALIGN_DIR / "red" / "red-done"
RUN_LOG_CSV = OUT_DIR / "crop_run_log.csv"

SMALL_SCALE = 0.0625

MARGIN_X_FULL = 800
MARGIN_Y_FULL = 0
TRIM_Y_FULL   = 800
SLICE_H       = 3000

MIN_RED_PIXELS = 125
MIN_ROI_HEIGHT = 1000
SIZE_TOL_PX    = 2
MIN_YELLOW_PIXELS = 80

# =========================
# alignment QC threshold
# =========================
MIN_OVERLAP_SCORE = 0.7
MIN_PHASE_RESPONSE = 0.3
MAX_SHIFT_PX = 100

QC_PNG_DIR = os.path.join(OUT_DIR, "48hr-yellow-align-qc")

PAIR_RE = re.compile(
    r'''
    ^
    (?:run\d{8}-)?  # Ignore an optional leading runYYYYMMDD-
    (exp[0-9A-Za-z]+|(?:no\d+|run\d{8}))  # Start of the pairing key
    -([A-Z]\d+-[^-]+)  # batch-condition
    -(00hr|48hr)\.tif$
    ''',
    re.IGNORECASE | re.VERBOSE
)

# =========================
# INITIALIZATION
# =========================
def ensure_dirs():
    Path(OUT_DIR).mkdir(parents=True, exist_ok=True)
    Path(QC_PNG_DIR).mkdir(parents=True, exist_ok=True)

def ensure_run_log():
    if not os.path.exists(RUN_LOG_CSV):
        with open(RUN_LOG_CSV, "w", newline="", encoding="utf-8-sig") as f:
            csv.writer(f).writerow([
                "timestamp",
                "key",
                "status",
                "error",
                "dx_48hr",
                "dy_48hr",
                "overlap_score_48hr",
                "phase_response_48hr",
                "shift_tag_48hr"
            ])

def move_with_suffix(src, dst_dir):
    Path(dst_dir).mkdir(parents=True, exist_ok=True)

    p = Path(src)
    dst = Path(dst_dir) / p.name
    i = 2
    while dst.exists():
        dst = Path(dst_dir) / f"{p.stem}-{i}{p.suffix}"
        i += 1

    move(p, dst)
    return dst.name

def move_red_and_xcf(key):
    moved = []

    for f in os.listdir(RED_DIR):
        fl = f.lower()
        if fl.startswith(key.lower()) and (
            fl.endswith(".png") or fl.endswith(".xcf")
        ):
            src = os.path.join(RED_DIR, f)
            new_name = move_with_suffix(src, RED_DONE_DIR)
            moved.append(new_name)

    return moved

def append_run_log(key, status, error="", shift=None):
    if shift is None:
        shift = {}

    with open(RUN_LOG_CSV, "a", newline="", encoding="utf-8-sig") as f:
        csv.writer(f).writerow([
            datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
            key,
            status,
            error,
            shift.get("dx", ""),
            shift.get("dy", ""),
            shift.get("overlap_score", ""),
            shift.get("phase_response", ""),
            shift.get("tag", "")
        ])

# =========================
# PAIR DETECTION
# =========================
def list_pairs():
    """
    Detect image pairs based on annotated PNG files in RED_DIR.

    Rules:
    - Use files matching *-red.png, *-red1.png, *-red2.png,
      or *-red3.png to determine the pairing key.
    - TIFF filenames may contain an additional leading date or run prefix.
    - If an annotated PNG exists but the corresponding TIFF is missing,
      print a warning and continue.
    - Print a warning for annotated PNG filenames that do not follow
      the expected naming convention.
    """

    red_files = os.listdir(RED_DIR)

    if len(red_files) == 0:
        raise RuntimeError(f"No PNG files found in {RED_DIR}")

    keys = set()

    # --- Validate red filenames and collect pairing keys ---
    for f in red_files:
        fl = f.lower()

        # PNG filename resembles a red annotation file but does not follow the expected naming rule.
        if fl.endswith(".png") and re.search(r"-red(?:[123])?\.png$", fl):
            m = re.match(r'^(.+)-(00hr|48hr)-red(?:[123])?\.png$', f, re.IGNORECASE)
            if m:
                keys.add(m.group(1).lower())
            else:
                print(f"[WARNING] red filename does not match rule: {f}")

    pairs = []

    # --- find corresponding tif files (date-flexible) ---
    for key in sorted(keys):
        # --- case-insensitive exact match by filename (robust on Windows) ---
        want00 = f"{key}-00hr.tif".lower()
        want48 = f"{key}-48hr.tif".lower()

        f00 = [p for p in Path(INPUT_DIR).glob("*.tif") if p.name.lower().endswith(want00)]
        f48 = [p for p in Path(INPUT_DIR).glob("*.tif") if p.name.lower().endswith(want48)]

        if f00 and f48:
            # Use the first match if multiple TIFF files are found.
            pairs.append((key, str(f00[0]), str(f48[0])))
        else:
            if not f00:
                print(f"[WARNING] 00hr tif missing for key: {key}")
            if not f48:
                print(f"[WARNING] 48hr tif missing for key: {key}")

    return pairs

def pick_red_path(key, timepoint):
    """
    Search for annotated PNG files in the following order:

    - key-timepoint-red1.png
    - key-timepoint-red2.png
    - key-timepoint-red3.png
    - key-timepoint-red.png as a fallback
    """
    cand = []
    for n in ("1", "2", "3"):
        cand.append(os.path.join(RED_DIR, f"{key}-{timepoint}-red{n}.png"))
    cand.append(os.path.join(RED_DIR, f"{key}-{timepoint}-red.png"))

    for p in cand:
        if os.path.exists(p):
            return p
    raise FileNotFoundError(f"red png not found for key={key}, tp={timepoint}")


# =========================
# SLICE EXPORT
# =========================
def split_and_save(roi, out_dir, base, label):
    H = roi.shape[0]
    n = (H + SLICE_H - 1) // SLICE_H
    pad = 2
    Path(out_dir).mkdir(parents=True, exist_ok=True)

    for i in range(n):
        y1 = i * SLICE_H
        y2 = min(H, (i + 1) * SLICE_H)
        piece = roi[y1:y2]
        fname = f"{base}-{str(i + 1).zfill(pad)}-{label}.tif"
        tiff.imwrite(os.path.join(out_dir, fname), piece)

# =========================
# RED LINE DETECTION
# =========================
def red_mask_strict(bgr):
    b, g, r = cv2.split(bgr)
    mask_rgb = (r > 170) & (g < 110) & (b < 110)

    hsv = cv2.cvtColor(bgr, cv2.COLOR_BGR2HSV)
    h, s, v = cv2.split(hsv)
    mask_hsv = ((h < 10) | (h > 170)) & (s > 80) & (v > 80)

    mask = (mask_rgb & mask_hsv).astype(np.uint8)
    return cv2.morphologyEx(mask, cv2.MORPH_CLOSE,
                             np.ones((3, 3), np.uint8), 1)

def merge_close_ranges(ranges, min_sep=10):
    if not ranges:
        return []
    ranges = sorted(ranges)
    out = [ranges[0]]
    for x1, x2 in ranges[1:]:
        u1, u2 = out[-1]
        if x1 <= u2 + min_sep:
            out[-1] = (min(u1, x1), max(u2, x2))
        else:
            out.append((x1, x2))
    return out

def expected_n_from_red_filename(red_path):
    """
    red.png  -> 3
    red1.png -> 1
    red2.png -> 2
    red3.png -> 3
    """
    name = os.path.basename(red_path).lower()
    m = re.search(r"red(\d)\.png$", name)
    if m:
        return int(m.group(1))
    if name.endswith("-red.png"):
        return 3
    return 3

def get_x_ranges_from_red(red, margin_small, expected_n, context=""):
    mask = red_mask_strict(red)
    num, _, stats, _ = cv2.connectedComponentsWithStats(mask, 8)
    ranges = []
    H, W = mask.shape

    for i in range(1, num):
        x, y, w, h, area = stats[i]
        if area < 50 or w < 10:
            continue
        ranges.append((max(0, x - margin_small),
                       min(W, x + w + margin_small)))

    ranges = merge_close_ranges(ranges)

    detected_n = len(ranges)

    if detected_n != expected_n:
        print(f"[WARNING] {context}: red specified {expected_n}, "
              f"but detected {detected_n}")

    if detected_n < expected_n:
        raise RuntimeError(
            f"Failed to detect required {expected_n} red lines "
            f"(detected {detected_n})"
        )

    ranges = sorted(ranges, key=lambda r: r[1] - r[0],
                    reverse=True)[:expected_n]
    return sorted(ranges)

def get_y_range_from_red(red, margin_y_small, trim_y_small):
    mask = red_mask_strict(red)
    if np.count_nonzero(mask) < MIN_RED_PIXELS:
        raise RuntimeError("Too few red pixels")
    ys, _ = np.where(mask > 0)
    y1 = ys.min() - margin_y_small + trim_y_small
    y2 = ys.max() + margin_y_small - trim_y_small
    return int(max(0, y1)), int(min(mask.shape[0], y2))

def get_y_range_from_red_no_trim(red, margin_y_small):
    mask = red_mask_strict(red)
    if np.count_nonzero(mask) < MIN_RED_PIXELS:
        raise RuntimeError("Too few red pixels")
    ys, _ = np.where(mask > 0)
    y1 = ys.min() - margin_y_small
    y2 = ys.max() + margin_y_small
    return int(max(0, y1)), int(min(mask.shape[0], y2))

# =========================
# 00HR PROCESSING
# =========================
def assert_red_matches_small_ref_00hr(key, red):
    ref = cv2.imread(os.path.join(PNG_DIR, f"{key}-00hr_small_gray.png"))
    if ref is None:
        raise RuntimeError("00hr small not found")
    Hr, Wr = red.shape[:2]
    Hs, Ws = ref.shape[:2]
    if abs(Hr - Hs) > SIZE_TOL_PX or abs(Wr - Ws) > SIZE_TOL_PX:
        raise RuntimeError("00hr red/small size mismatch")

def process_one_00hr(key, tif_path, red_path):
    expected_n = expected_n_from_red_filename(red_path)

    red = cv2.imread(red_path)
    if red is None:
        raise RuntimeError("00hr red read failed")
    img = tiff.imread(tif_path)

    assert_red_matches_small_ref_00hr(key, red)

    mx = int(MARGIN_X_FULL * SMALL_SCALE)
    my = int(MARGIN_Y_FULL * SMALL_SCALE)
    ty = int(TRIM_Y_FULL * SMALL_SCALE)

    x_ranges = get_x_ranges_from_red(
        red, mx, expected_n, context=f"{key} 00hr"
    )
    y1s, y2s = get_y_range_from_red(red, my, ty)

    fy1 = int(round(y1s / SMALL_SCALE))
    fy2 = int(round(y2s / SMALL_SCALE))

    for i, (x1s, x2s) in enumerate(x_ranges, 1):
        fx1 = int(round(x1s / SMALL_SCALE))
        fx2 = int(round(x2s / SMALL_SCALE))
        roi = img[fy1:fy2, fx1:fx2]

        tiff.imwrite(os.path.join(
            OUT_DIR, f"{key}-ROI{i:02d}-00hr.tif"), roi)
        split_and_save(
            roi,
            os.path.join(OUT_DIR, f"{key}-ROI{i:02d}"),
            f"{key}-ROI{i:02d}", "00hr"
        )

# =========================
# 48hr yellow shift
# =========================
def yellow_mask_from_red(red):
    hsv = cv2.cvtColor(red, cv2.COLOR_BGR2HSV)
    h, s, v = cv2.split(hsv)
    m = ((h >= 12) & (h <= 50) & (s >= 80) & (v >= 80)).astype(np.uint8) * 255
    return cv2.morphologyEx(m, cv2.MORPH_OPEN,
                             np.ones((3, 3), np.uint8), 1)

def load_48hr_masks(key):
    small = cv2.imread(
        os.path.join(PNG_DIR, f"{key}-48hr_yellow_mask.png"), 0)
    if small is None:
        raise RuntimeError("48hr yellow mask missing")
    return small

def pad_common(a, b):
    H = max(a.shape[0], b.shape[0])
    W = max(a.shape[1], b.shape[1])
    A = np.zeros((H, W), np.float32)
    B = np.zeros((H, W), np.float32)
    A[:a.shape[0], :a.shape[1]] = a / 255.0
    B[:b.shape[0], :b.shape[1]] = b / 255.0
    return A, B

def overlap_score(a, b, dx, dy):
    H, W = a.shape
    M = np.float32([[1, 0, dx], [0, 1, dy]])
    s = cv2.warpAffine(b, M, (W, H),
                       flags=cv2.INTER_NEAREST)
    inter = np.count_nonzero((a > 0) & (s > 0))
    uni = np.count_nonzero((a > 0) | (s > 0))
    return 0 if uni == 0 else inter / uni

def choose_best_shift(a, b):
    A, B = pad_common(a, b)
    (dx, dy), resp = cv2.phaseCorrelate(A, B)
    dx, dy = int(round(dx)), int(round(dy))
    cands = [(dx, dy, "as_is"), (-dx, -dy, "negated")]
    best = None
    for x, y, tag in cands:
        sc = overlap_score(a, b, x, y)
        item = (sc, resp, x, y, tag)
        if best is None or item > best:
            best = item
    sc, resp, x, y, tag = best
    return x, y, sc, resp, tag

def save_qc_png(path, a, b, dx, dy):
    H, W = a.shape
    base = cv2.cvtColor(a, cv2.COLOR_GRAY2BGR)
    M = np.float32([[1, 0, dx], [0, 1, dy]])
    s = cv2.warpAffine(b, M, (W, H),
                       flags=cv2.INTER_NEAREST)
    base[:, :, 2] = np.maximum(base[:, :, 2], s)
    cv2.imwrite(path, base)

def warn_if_yellow_missing(mask, context, min_pixels=MIN_YELLOW_PIXELS):
    n = np.count_nonzero(mask)
    if n < min_pixels:
        print(
            f"[WARNING] {context}: yellow mask too small or missing "
            f"(pixels={n}, threshold={min_pixels})"
        )

def process_one_48hr(key, tif_path, red_path):
    expected_n = expected_n_from_red_filename(red_path)

    red = cv2.imread(red_path)
    if red is None:
        raise RuntimeError("48hr red read failed")
    img = tiff.imread(tif_path)

    y_small = load_48hr_masks(key)
    y_red = yellow_mask_from_red(red)

    warn_if_yellow_missing(
        y_small,
        context=f"{key} 48hr yellow_small"
    )
    warn_if_yellow_missing(
        y_red,
        context=f"{key} 48hr yellow_from_red"
    )

    dx, dy, sc, resp, tag = choose_best_shift(y_small, y_red)

    # =====================================
    # Stop before cropping if the alignment QC criteria are not met.
    # =====================================
    if sc < MIN_OVERLAP_SCORE:
        raise RuntimeError(
            f"[ALIGNMENT_FAILED_OVERLAP] "
            f"overlap_score={sc:.3f}"
        )

    if resp < MIN_PHASE_RESPONSE:
        raise RuntimeError(
            f"[ALIGNMENT_FAILED_PHASE] "
            f"phase_response={resp:.3f}"
        )

    if abs(dx) > MAX_SHIFT_PX or abs(dy) > MAX_SHIFT_PX:
        raise RuntimeError(
            f"[ALIGNMENT_FAILED_SHIFT_TOO_LARGE] "
            f"dx={dx}, dy={dy}"
        )

    save_qc_png(
        os.path.join(QC_PNG_DIR,
                     f"{key}-48hr-yellow-align-qc.png"),
        y_small, y_red, dx, dy
    )

    mx = int(MARGIN_X_FULL * SMALL_SCALE)
    my = int(MARGIN_Y_FULL * SMALL_SCALE)
    ty = int(TRIM_Y_FULL * SMALL_SCALE)

    x_r = get_x_ranges_from_red(
        red, mx, expected_n, context=f"{key} 48hr"
    )
    y1r, y2r = get_y_range_from_red_no_trim(red, my)

    Hs, Ws = y_small.shape
    x_s = [(max(0, min(Ws, x1 + dx)),
            max(0, min(Ws, x2 + dx))) for x1, x2 in x_r]
    y1s = max(0, min(Hs, y1r + dy + ty))
    y2s = max(0, min(Hs, y2r + dy - ty))

    fy1 = int(round(y1s / SMALL_SCALE))
    fy2 = int(round(y2s / SMALL_SCALE))

    for i, (x1s, x2s) in enumerate(x_s, 1):
        fx1 = int(round(x1s / SMALL_SCALE))
        fx2 = int(round(x2s / SMALL_SCALE))
        roi = img[fy1:fy2, fx1:fx2]

        tiff.imwrite(os.path.join(
            OUT_DIR, f"{key}-ROI{i:02d}-48hr.tif"), roi)
        split_and_save(
            roi,
            os.path.join(OUT_DIR, f"{key}-ROI{i:02d}"),
            f"{key}-ROI{i:02d}", "48hr"
        )
    return {
        "dx": dx,
        "dy": dy,
        "overlap_score": sc,
        "phase_response": resp,
        "tag": tag
    }

# =========================
# MAIN
# =========================
def main():
    ensure_dirs()
    ensure_run_log()

    n_success = 0

    for key, f00, f48 in list_pairs():
        print(f"\n=== {key} ===")
        try:
            # --- 00hr ---
            process_one_00hr(
                key, f00,
                pick_red_path(key, "00hr")
            )
            
            # --- 48hr processing and alignment information ---
            shift_info = process_one_48hr(
                key, f48,
                pick_red_path(key, "48hr")
            )

            print("  OK")

            n_success += 1

            # Move processed annotation files.
            move_red_and_xcf(key)

            # Record successful processing.
            append_run_log(
                key=key,
                status="OK",
                error="",
                shift=shift_info
            )

        except Exception as e:
            print("  NG:", e)

            # Record failed processing.
            append_run_log(
                key=key,
                status="NG",
                error=str(e),
                shift=None
            )
    
    if n_success == 0:
        raise RuntimeError("No valid ROI generated")

    print("\nDONE")

# =========================
# ENTRY POINT
# =========================
if __name__ == "__main__":
    main()
