#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Scratch Assay wound-healing analysis pipeline (Cellpose batch runner)

Overview
--------
For each ROI image set:

1. Detect the wound and perform Cellpose segmentation.
2. Quantify cell migration.
3. If wound detection fails, retry after a small image rotation.
4. If detection still fails, mark the slice as failed.

Notes
-----
• Quantitative results are derived from exported NumPy masks.
• PNG files are generated for visualization and QC only.
• Small size mismatches between paired images are corrected
  automatically by center cropping.
"""

import csv
import datetime as dt
from dataclasses import dataclass
from pathlib import Path
import numpy as np
import tifffile as tiff
import matplotlib.pyplot as plt
from cellpose import models
import cv2
from PIL import Image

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
# INPUT / OUTPUT
# =========================
DATA_DIR = DATA_ROOT / "cropped" / EXP_NAME
OUT_ROOT = DATA_ROOT / "cellpose_result" / EXP_NAME
OUT_ROOT.mkdir(parents=True, exist_ok=True)

# =========================
# LOG
# =========================
LOG_DIR = DATA_ROOT / "analysis_logs"
LOG_DIR.mkdir(parents=True, exist_ok=True)

# Fixed cell diameter for 00hr images
# True: use fixed diameter
# False: estimate automatically
USE_FIXED_DIAMETER_00 = True
DIAMETER_00_FIXED = 25     # Cell diameter (pixels)

# Fixed cell diameter for 48hr images
DIAMETER_48_FIXED = 25     # Cell diameter (pixels)

# Cellpose / wound detection settings
CELLPROB = 0.0
CORE_THRESHOLD = 0.01

# QC warning thresholds (adjust if necessary)
EMPTY_MASK_FRAC_00 = 0.002     # 00hr cell mask is nearly empty (0.2%)
EMPTY_MASK_FRAC_48 = 0.002     # 48hr cell mask is nearly empty (0.2%)
WOUND_AREA_MIN_PX  = 3000      # Minimum wound area
BORDER_MARGIN_PX   = 2         # Margin for detecting wound contact with image borders (pixels)

# Rotation angles (degrees) used when wound detection fails
ROTATION_ANGLES = [0, +5, -5]

# =========================================
# ROI size mismatch auto-fix settings
# =========================================

AUTO_FIX_SIZE_MISMATCH = True
SIZE_MISMATCH_MAX = 32

# =========================
# CSV log
# =========================
LOG_COLUMNS = [
    "timestamp",
    "ROI_folder",
    "slice",
    "result_status",   # RESULT_SAVED / RESULT_NOT_SAVED
    "message_codes",   # Semicolon-separated list of message codes
    "message",         # Human-readable message
    "angle_used",      # 0: detected without rotation; +5/-5: first detected after rotation; blank: RESULT_NOT_SAVED
    "path_00hr",
    "path_48hr",
    "out_dir"
]

def now_stamp():
    return dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S")

def make_log_path():
    ts = dt.datetime.now().strftime("%Y%m%d_%H%M%S")
    return LOG_DIR / f"analysis_log_{ts}.csv"

def init_log_file(log_path: Path):
    newfile = not log_path.exists()
    if newfile:
        with open(log_path, "w", newline="", encoding="utf-8-sig") as f:
            w = csv.writer(f)
            w.writerow(LOG_COLUMNS)

def append_log(log_path: Path, row: dict):
    out = [row.get(k, "") for k in LOG_COLUMNS]
    with open(log_path, "a", newline="", encoding="utf-8-sig") as f:
        w = csv.writer(f)
        w.writerow(out)

def rotate_keep_size(img: np.ndarray, angle_deg: float) -> np.ndarray:
    """
    Rotate an image without changing its dimensions.
    """
    h, w = img.shape
    center = (w // 2, h // 2)

    M = cv2.getRotationMatrix2D(center, angle_deg, 1.0)
    rotated = cv2.warpAffine(
        img, M, (w, h),
        flags=cv2.INTER_LINEAR,
        borderMode=cv2.BORDER_CONSTANT,
        borderValue=0
    )
    return rotated

def crop_center_fraction(img: np.ndarray, frac: float = 0.9) -> np.ndarray:
    """
    Crop the central region of an image by the specified fraction.
    """
    h, w = img.shape
    dh = int(h * (1 - frac) / 2)
    dw = int(w * (1 - frac) / 2)
    return img[dh:h - dh, dw:w - dw]

# =========================
# Analysis error
# =========================
class AnalysisError(Exception):
    def __init__(self, code: str, msg: str):
        super().__init__(msg)
        self.code = code
        self.msg = msg

# =========================
# Utility functions
# =========================
def load_gray(path: Path) -> np.ndarray:
    try:
        img = tiff.imread(path)
    except Exception as e:
        raise AnalysisError("TIF_READ_ERROR", f"Failed to read TIFF file: {type(e).__name__}: {e}")

    img = np.squeeze(img)
    if img.ndim == 3:
        # Convert RGB-like images to grayscale.
        img = img.mean(axis=-1)
    if img.ndim != 2:
        # Reject unsupported image dimensions.
        raise AnalysisError("INVALID_IMAGE_DIM", f"Unexpected image dimensions: ndim={img.ndim}, shape={img.shape}")
    return img.astype(np.float32)

def fix_size_mismatch(img00, img48, roi_id, slice_id):

    h00, w00 = img00.shape[:2]
    h48, w48 = img48.shape[:2]

    dh = abs(h00 - h48)
    dw = abs(w00 - w48)

    if dh == 0 and dw == 0:
        return img00, img48

    if not AUTO_FIX_SIZE_MISMATCH:
        raise RuntimeError(
            f"[SIZE_MISMATCH] {roi_id}-{slice_id}: "
            f"{img00.shape} vs {img48.shape}"
        )

    if dh > SIZE_MISMATCH_MAX or dw > SIZE_MISMATCH_MAX:
        raise RuntimeError(
            f"[SIZE_MISMATCH_TOO_LARGE] {roi_id}-{slice_id}: "
            f"{img00.shape} vs {img48.shape}"
        )

    print(
        f"  WARNING {roi_id}-{slice_id}: "
        f"size mismatch {img00.shape} vs {img48.shape} "
        f"→ center crop applied"
    )

    h = min(h00, h48)
    w = min(w00, w48)

    def center_crop(img, h, w):
        y0 = (img.shape[0] - h) // 2
        x0 = (img.shape[1] - w) // 2
        return img[y0:y0+h, x0:x0+w]

    img00 = center_crop(img00, h, w)
    img48 = center_crop(img48, h, w)

    return img00, img48

@dataclass
class AnalyzeResult:
    height_px: int
    width_px: int
    wound_area: int
    migrated_area: int
    remaining_area: int
    healing_ratio: float
    angle_used: float
    analysis_height_px: int
    analysis_width_px: int
    diameter_00_used: float
    diameter_48_used: float
    message_codes: list
    message_texts: list

def analyze_pair_core_arrays(
    img00: np.ndarray,
    img48: np.ndarray,
    out_dir: Path,
    model,
    angle_used: float,
    orig_H: int,
    orig_W: int
) -> AnalyzeResult:
    out_dir.mkdir(parents=True, exist_ok=True)

    H, W = img00.shape

    diameter_00_used = DIAMETER_00_FIXED if USE_FIXED_DIAMETER_00 else None
    diameter_48_used = DIAMETER_48_FIXED

    # --- 00hr Cellpose ---
    try:
        eval_kwargs = {
            "cellprob_threshold": CELLPROB,
            "augment": False,
        }

        if USE_FIXED_DIAMETER_00:
            eval_kwargs["diameter"] = DIAMETER_00_FIXED

        masks00, _, _ = model.eval(img00, **eval_kwargs)
    except Exception as e:
        raise AnalysisError("CELLPOSE_ERROR", f"00hr Cellpose failed: {type(e).__name__}: {e}")

    cell_mask_00 = masks00 > 0

    # Save the 00hr segmentation overlay.
    plt.figure(figsize=(4, 8))
    plt.imshow(img00, cmap="gray")
    plt.contour(cell_mask_00, colors="red", linewidths=0.4)
    plt.axis("off")
    plt.savefig(out_dir / "cellpose_cells_00hr.png", dpi=200, bbox_inches="tight")
    plt.close()

    # Collect QC warning messages.
    msg_codes = []
    msg_texts = []

    cell_frac_00 = float(cell_mask_00.mean())
    if cell_frac_00 < EMPTY_MASK_FRAC_00:
        msg_codes.append("EMPTY_CELL_MASK_00")
        msg_texts.append(f"00hr Cellposeがほぼ空（cell_fraction={cell_frac_00:.6f}）")

    # --- wound core detection ---
    cell_fraction_x = cell_mask_00.mean(axis=0)
    core_cols = cell_fraction_x < CORE_THRESHOLD

    labels = np.diff(np.concatenate([[0], core_cols.astype(np.int8), [0]]))
    starts = np.where(labels == 1)[0]
    ends   = np.where(labels == -1)[0]

    if len(starts) == 0:
        raise AnalysisError(
            "NO_WOUND_CORE",
            "Wound detection failed: no low-cell-density vertical band was detected."
        )

    idx = int(np.argmax(ends - starts))
    x0 = int((starts[idx] + ends[idx]) // 2)

    xL = np.zeros(H, dtype=int)
    xR = np.zeros(H, dtype=int)

    for y in range(H):
        left = np.where(cell_mask_00[y, :x0])[0]
        right = np.where(cell_mask_00[y, x0:])[0]
        xL[y] = int(left[-1]) if len(left) > 0 else 0
        xR[y] = int(x0 + right[0]) if len(right) > 0 else (W - 1)

    wound_roi_00 = np.zeros_like(cell_mask_00, dtype=bool)
    for y in range(H):
        wound_roi_00[y, xL[y]:xR[y]] = True

    wound_area = int(wound_roi_00.sum())
    if wound_area < WOUND_AREA_MIN_PX:
        msg_codes.append("WOUND_AREA_TOO_SMALL")
        msg_texts.append(f"Wound area is too small（wound_area={wound_area} px < {WOUND_AREA_MIN_PX}）")

    # Check whether the wound ROI is close to the left or right image border.
    ys, xs = np.where(wound_roi_00)
    if ys.size == 0 or xs.size == 0:
        raise AnalysisError("EMPTY_WOUND_ROI", "wound_roi_00 is empty (internal error).")

    ymin, ymax = int(ys.min()), int(ys.max())
    xmin, xmax = int(xs.min()), int(xs.max())

    if xmin <= BORDER_MARGIN_PX or xmax >= W - 1 - BORDER_MARGIN_PX:
        msg_codes.append("WOUND_TOUCHING_LR_BORDER")
        msg_texts.append(
            f"Wound ROI is close to the left or right image border（bbox=({xmin},{ymin})-({xmax},{ymax}), "
            f"margin={BORDER_MARGIN_PX}px）"
        )

    # =========================
    # 48hr ROI-limited Cellpose
    # =========================
    img48_crop = img48[ymin:ymax+1, xmin:xmax+1]

    try:
        eval_kwargs_48 = {
            "cellprob_threshold": CELLPROB,
            "augment": False,
            "diameter": DIAMETER_48_FIXED,
        }

        masks48_crop, _, _ = model.eval(
            img48_crop,
            **eval_kwargs_48
        )
    except Exception as e:
        raise AnalysisError(
            "CELLPOSE_ERROR",
            f"48hr Cellpose失敗: {type(e).__name__}: {e}"
        )

    cell_mask_48_crop = masks48_crop > 0

    cell_mask_48 = np.zeros_like(wound_roi_00, dtype=bool)
    cell_mask_48[ymin:ymax+1, xmin:xmax+1] = cell_mask_48_crop

    # =========================
    # 48hr Cellpose QC
    # =========================
    cell_frac_48 = float(cell_mask_48.mean())
    is_empty_48 = cell_frac_48 < EMPTY_MASK_FRAC_48

    if is_empty_48:
        msg_codes.append("EMPTY_CELL_MASK_48")
        msg_texts.append(
            f"48hr Cellposeが少ない（cell_fraction={cell_frac_48:.6f}）"
        )

    # =========================
    # Migration / remaining area
    # =========================

    # Initialize masks and metrics.
    migrated = np.zeros_like(wound_roi_00, dtype=bool)
    remaining = np.zeros_like(wound_roi_00, dtype=bool)
    healing_ratio = float("nan")

    if not is_empty_48:
        migrated = wound_roi_00 & cell_mask_48
        remaining = wound_roi_00 & (~cell_mask_48)

        migrated_area = int(migrated.sum())
        remaining_area = int(remaining.sum())

        if migrated_area == 0:
            msg_codes.append("NO_MIGRATION_DETECTED")
            msg_texts.append("No cell migration was detected (migrated_area=0).")

        healing_ratio = (
            float(migrated_area / wound_area)
            if wound_area > 0 else float("nan")
        )
    else:
        # Skip migration analysis if the 48hr cell mask is empty.
        migrated_area = 0
        remaining_area = int(wound_roi_00.sum())
        healing_ratio = float("nan")

    # =========================
    # Export masks (.npy)
    # =========================
    try:
        np.save(out_dir / "cell_mask_00.npy", cell_mask_00.astype(np.uint8))
        np.save(out_dir / "wound_roi_00.npy", wound_roi_00.astype(np.uint8))
        np.save(out_dir / "migrated_mask.npy", migrated.astype(np.uint8))
    except Exception as e:
        print("Mask export failed:", e)

    # =========================
    # Save results.csv
    # =========================
    with open(out_dir / "results.csv", "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow([
            "height_px",
            "width_px",
            "wound_area_px",
            "migrated_area_px",
            "remaining_area_px",
            "healing_ratio",
            "angle_used",
            "analysis_height_px",
            "analysis_width_px",
            "diameter_00_used",
            "diameter_48_used"
        ])
        writer.writerow([
            orig_H,
            orig_W,
            wound_area,
            migrated_area,
            remaining_area,
            f"{healing_ratio:.6f}",
            angle_used,
            H,
            W,
            diameter_00_used,
            diameter_48_used
        ])

    # =========================
    # Save QC images
    # =========================
    plt.figure(figsize=(4, 8))
    plt.imshow(wound_roi_00, cmap="gray")
    plt.axis("off")
    plt.savefig(out_dir / "wound_roi_00.png", dpi=200, bbox_inches="tight")
    plt.close()

    plt.figure(figsize=(4, 8))
    plt.imshow(img48, cmap="gray")
    plt.contour(migrated, colors="red", linewidths=0.5)
    plt.axis("off")
    plt.savefig(out_dir / "migrated_overlay_48.png", dpi=200, bbox_inches="tight")
    plt.close()

    # =========================
    # Generate qc_overlay_combined.png
    # =========================
    try:
        ptp_val = np.ptp(img48)
        min_val = img48.min()

        if ptp_val == 0:
            ptp_val = 1e-6

        # Normalize the 48hr image.
        base = (img48 - min_val) / ptp_val
        base = (base * 255).astype(np.uint8)
        base_rgb = np.stack([base] * 3, axis=-1)

        overlay = base_rgb.astype(np.float32)

        # Fill migrated regions in red.
        if migrated.sum() > 0:
            red_alpha = 0.35
            overlay[migrated, 0] = (
                overlay[migrated, 0] * (1 - red_alpha) + 255 * red_alpha
            )
            overlay[migrated, 1] *= (1 - red_alpha)
            overlay[migrated, 2] *= (1 - red_alpha)

        # Fill regions outside the initial wound ROI in cyan.
        if wound_roi_00.sum() > 0:
            cell_side = ~wound_roi_00
            cyan_alpha = 0.25
            overlay[cell_side, 1] = (
                overlay[cell_side, 1] * (1 - cyan_alpha) + 255 * cyan_alpha
            )
            overlay[cell_side, 2] = (
                overlay[cell_side, 2] * (1 - cyan_alpha) + 255 * cyan_alpha
            )

        overlay_img = np.clip(overlay, 0, 255).astype(np.uint8)

        plt.figure(figsize=(4, 8))
        plt.imshow(overlay_img)

        # Draw 00hr cell contours in cyan.
        if cell_mask_00.sum() > 0:
            plt.contour(cell_mask_00, colors="cyan", linewidths=0.4)

        plt.axis("off")
        plt.savefig(out_dir / "qc_overlay_combined.png",
                    dpi=200, bbox_inches="tight")
        plt.close()

    except Exception as e:
        print("QC overlay generation failed:", e)

    return AnalyzeResult(
        height_px=orig_H,
        width_px=orig_W,
        wound_area=wound_area,
        migrated_area=migrated_area,
        remaining_area=remaining_area,
        healing_ratio=healing_ratio,
        angle_used=angle_used,
        analysis_height_px=H,
        analysis_width_px=W,
        diameter_00_used=diameter_00_used,
        diameter_48_used=diameter_48_used,
        message_codes=msg_codes,
        message_texts=msg_texts
    )

def analyze_pair(img00_path: Path, img48_path: Path, out_dir: Path, model) -> AnalyzeResult:
    last_error = None

    # Load each image once.
    img00_base = load_gray(img00_path)
    img48_base = load_gray(img48_path)

    roi_id = img00_path.parent.name
    slice_id = img00_path.stem.replace("-00hr", "")

    # Correct small size mismatches between paired images.
    img00_base, img48_base = fix_size_mismatch(
        img00_base,
        img48_base,
        roi_id,
        slice_id
    )

    orig_H, orig_W = img00_base.shape

    for angle in ROTATION_ANGLES:
        try:
            if angle == 0:
                return analyze_pair_core_arrays(
                    img00_base,
                    img48_base,
                    out_dir,
                    model,
                    angle_used=angle,
                    orig_H=orig_H,
                    orig_W=orig_W
                )

            # Retry after rotating and center-cropping both images.
            img00_r = rotate_keep_size(img00_base, angle)
            img48_r = rotate_keep_size(img48_base, angle)

            img00_r = crop_center_fraction(img00_r, frac=0.9)
            img48_r = crop_center_fraction(img48_r, frac=0.9)

            return analyze_pair_core_arrays(
                img00_r,
                img48_r,
                out_dir,
                model,
                angle_used=angle,
                orig_H=orig_H,
                orig_W=orig_W
            )

        except AnalysisError as e:
            if e.code == "NO_WOUND_CORE":
                last_error = e
                continue
            else:
                raise

    if last_error is not None:
        raise last_error

    raise AnalysisError(
        "WOUND_DETECTION_FAILED",
        "Wound detection failed for all configured rotation angles."
    )

# =========================
# main
# =========================
def main():
    print(f"DATA_DIR: {DATA_DIR}")
    print(f"Exists: {DATA_DIR.exists()}")

    if not DATA_DIR.exists():
        raise RuntimeError(f"DATA_DIR not found: {DATA_DIR}")

    # =========================================================
    # Preflight: validate DATA_DIR structure
    # =========================================================
    subdirs = sorted([
        p for p in DATA_DIR.iterdir()
        if p.is_dir() and not p.name.startswith(".")
    ])

    tif_files = sorted([
        p for p in DATA_DIR.iterdir()
        if p.is_file() and p.suffix.lower() in [".tif", ".tiff"]
    ])

    # No ROI folders found.
    if len(subdirs) == 0:

        msg_lines = [
            "[FATAL] No ROI folders found under DATA_DIR.",
            f"DATA_DIR = {DATA_DIR}",
            "",
            f"TIF files directly under DATA_DIR: {len(tif_files)}"
        ]

        for p in tif_files[:5]:
            msg_lines.append(f"  - {p.name}")

        msg_lines.extend([
            "",
            "Expected structure:",
            "  DATA_DIR/",
            "    ROI_FOLDER_1/",
            "    ROI_FOLDER_2/",
            "",
            "Fix:",
            "  Move tif files into an ROI folder, e.g.:",
            "    DATA_DIR/your-ROI-folder-name/*.tif"
        ])

        raise RuntimeError("\n".join(msg_lines))

    # List detected ROI folders.
    print(f"ROI folders detected ({len(subdirs)}):")
    for p in subdirs:
        print(f"  - {p.name}")

    # =========================================================
    # Batch processing
    # =========================================================
    log_path = make_log_path()
    init_log_file(log_path)

    print(f"[LOG] {log_path}")

    model = models.CellposeModel(gpu=True)

    for roi_dir in sorted(d for d in DATA_DIR.iterdir() if d.is_dir()):
        print(f"\n=== ROI folder: {roi_dir.name} ===", flush=True)

        f00_list = sorted(roi_dir.glob("*00hr.tif"))
        if len(f00_list) == 0:
            print("  (no 00hr files)")
            continue

        for f00 in f00_list:
            f48 = roi_dir / f00.name.replace("00hr", "48hr")
            base = f00.stem.replace("-00hr", "")
            out_dir = OUT_ROOT / roi_dir.name / base
            out_dir.mkdir(parents=True, exist_ok=True)

            done_file = out_dir / "CELLPOSE_DONE.txt"

            if done_file.exists():
                print(f"  SKIP already done: {base}", flush=True)
                continue

            if not f48.exists():
                print(f"  SKIP (no 48hr): {f00.name}", flush=True)
                append_log(log_path, {
                    "timestamp": now_stamp(),
                    "ROI_folder": roi_dir.name,
                    "slice": base,
                    "result_status": "RESULT_NOT_SAVED",
                    "message_codes": "NO_48HR_FILE",
                    "message": "48hr image not found. Skipped.",
                    "path_00hr": str(f00),
                    "path_48hr": str(f48),
                    "out_dir": str(out_dir)
                })
                continue

            try:
                res = analyze_pair(f00, f48, out_dir, model)

                done_file.write_text("done", encoding="utf-8")

                # Log successful analysis.
                append_log(log_path, {
                    "timestamp": now_stamp(),
                    "ROI_folder": roi_dir.name,
                    "slice": base,
                    "result_status": "RESULT_SAVED",
                    "message_codes": ";".join(res.message_codes),
                    "message": " / ".join(res.message_texts),
                    "path_00hr": str(f00),
                    "path_48hr": str(f48),
                    "out_dir": str(out_dir)
                })

                if res.message_codes:
                    print(
                        f"  OK: {base} "
                        f"(angle={res.angle_used}°, notes: {','.join(res.message_codes)})", flush=True
                    )
                else:
                    print(
                        f"  OK: {base} "
                        f"(angle={res.angle_used}°)", flush=True
                    )

            except AnalysisError as e:
                # Expected analysis failure.
                print(f"  ERROR {base}: [{e.code}] {e.msg}", flush=True)
                append_log(log_path, {
                    "timestamp": now_stamp(),
                    "ROI_folder": roi_dir.name,
                    "slice": base,
                    "result_status": "RESULT_NOT_SAVED",
                    "message_codes": e.code,
                    "message": e.msg,
                    "path_00hr": str(f00),
                    "path_48hr": str(f48),
                    "out_dir": str(out_dir)
                })

            except Exception as e:
                # Unexpected exception.
                msg = f"{type(e).__name__}: {e}"
                print(f"  ERROR {base}: [UNEXPECTED_EXCEPTION] {msg}", flush=True)
                append_log(log_path, {
                    "timestamp": now_stamp(),
                    "ROI_folder": roi_dir.name,
                    "slice": base,
                    "result_status": "RESULT_NOT_SAVED",
                    "message_codes": "UNEXPECTED_EXCEPTION",
                    "message": msg,
                    "path_00hr": str(f00),
                    "path_48hr": str(f48),
                    "out_dir": str(out_dir)
                })

    print("\nBatch analysis done.")
    print(f"[LOG] {log_path}")

if __name__ == "__main__":
    main()