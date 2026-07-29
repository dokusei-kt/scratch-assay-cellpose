#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Generate QC overview images for Scratch Assay Cellpose results.

Creates a 3-column overview for each ROI:

  [00 hr]  cellpose_cells_00hr.png (if available)
  [48 hr]  migrated_overlay_48.png
           (fallback: invaded_overlay_48.png)
  [QC]     qc_overlay_combined.png (if available, reuse it)
           otherwise generate a new QC overlay from the available masks.

Overlay rules (applied independently):

48 hr
  - If migrated_mask.npy is available, overlay the migrated region
    as a semi-transparent red mask.
  - Otherwise, no red fill is added.

00 hr
  - If wound_roi_00.npy is available, overlay the non-wound region
    (~wound_roi) as a semi-transparent cyan mask.
  - If cell_mask_00.npy is available, draw cyan cell contours.
  - Otherwise, extract the red guide lines from
    cellpose_cells_00hr.png and overlay them as thick cyan lines.

Outputs
  ScratchAssay_Cellpose_Result_QC_png_overview/*.png
      ROI overview images

  QC_candidates_48hr_overlay/*_qc.png
      QC images for individual slices

  QC_rejected_48hr_overlay/
      Directory for manually rejected slice images
"""

from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import numpy as np
import platform
import re
import cv2
import shutil

# =========================
# current directory based
# cellpose_result workspace execution style
# =========================
EXP_DIR = Path.cwd()
EXP_NAME = EXP_DIR.name

DATA_ROOT = EXP_DIR.parent.parent

CELLPOSE_RESULT_DIR = (
    DATA_ROOT
    / "cellpose_result"
    / EXP_NAME
)

BASE = CELLPOSE_RESULT_DIR

if not BASE.exists():
    raise RuntimeError(
        f"Cellpose result directory not found:\n{BASE}"
    )

OUT_DIR = (
    CELLPOSE_RESULT_DIR
    / "ScratchAssay_Cellpose_Result_QC_png_overview"
)
OUT_DIR.mkdir(exist_ok=True)

OVERLAY_SLICE_DIR = (
    CELLPOSE_RESULT_DIR
    / "QC_candidates_48hr_overlay"
)
OVERLAY_SLICE_DIR.mkdir(exist_ok=True)

QC_REJECTED_DIR = (
    CELLPOSE_RESULT_DIR
    / "QC_rejected_48hr_overlay"
)
QC_REJECTED_DIR.mkdir(exist_ok=True)

# =========================
# filenames
# =========================
IMG_00 = "cellpose_cells_00hr.png"
IMG_48_PRIMARY = "migrated_overlay_48.png"
IMG_48_FALLBACK = "invaded_overlay_48.png"
QC_COMBINED = "qc_overlay_combined.png"

NPY_MIGRATED = "migrated_mask.npy"
NPY_WOUND    = "wound_roi_00.npy"
NPY_CELL00   = "cell_mask_00.npy"

# =========================
# display settings
# =========================
LABEL_WIDTH = 240
FONT_RATIO = 0.15
BG = (255, 255, 255)
FG = (0, 0, 0)

# overlay params (tune later)
ALPHA_RED_FILL  = 0.35   # migrated fill
ALPHA_CYAN_FILL = 0.25   # non-wound fill
ALPHA_CYAN_LINE = 0.55   # cyan line alpha (for redline-derived)
CYAN_LINE_THICKNESS = 2  # thickness for cv2.drawContours (mask-derived)
REDLINE_DILATE_K = 3     # odd number recommended (3/5)

if platform.system() == "Windows":
    FONT_PATH = "C:/Windows/Fonts/arial.ttf"
else:
    FONT_PATH = "/System/Library/Fonts/Supplemental/Arial.ttf"

# =========================
# helpers
# =========================
def read_png_if_exists(p: Path):
    if p.exists():
        try:
            return Image.open(p)
        except Exception:
            return None
    return None

def extract_redline_mask_from_png(im: Image.Image) -> np.ndarray:
    """
    Extract red guide-line pixels from cellpose_cells_00hr.png
    without altering their shape.
    """
    arr = np.array(im.convert("RGB"))
    red = (arr[:, :, 0] > 200) & (arr[:, :, 1] < 80) & (arr[:, :, 2] < 80)
    return red.astype(np.uint8)  # 0/1

def dilate_mask(mask01: np.ndarray, ksize: int) -> np.ndarray:
    k = max(1, int(ksize))
    if k % 2 == 0:
        k += 1
    kernel = np.ones((k, k), np.uint8)
    return cv2.dilate(mask01.astype(np.uint8), kernel, iterations=1)

def overlay_fill_rgba(base_rgba: np.ndarray, mask_bool: np.ndarray, color_rgb, alpha_float: float) -> np.ndarray:
    """
    base_rgba: float32 (H,W,4) 0..255
    mask_bool: bool
    color_rgb: (r,g,b)
    alpha_float: 0..1
    """
    out = base_rgba.copy()
    if mask_bool is None or mask_bool.sum() == 0:
        return out

    r, g, b = color_rgb
    a = float(alpha_float)

    # only RGB blend, keep alpha=255
    out_rgb = out[..., :3]
    color = np.zeros_like(out_rgb)
    color[..., 0] = r
    color[..., 1] = g
    color[..., 2] = b

    out_rgb[mask_bool] = out_rgb[mask_bool] * (1.0 - a) + color[mask_bool] * a
    out[..., :3] = out_rgb
    out[..., 3] = 255
    return out

def overlay_cyan_line_from_cellmask(base_rgba_u8: np.ndarray, cell_mask: np.ndarray, thickness: int) -> np.ndarray:
    """
    Draw cyan contours from cell_mask_00.npy.
    """
    out = base_rgba_u8.copy()
    if cell_mask is None or cell_mask.sum() == 0:
        return out

    mask_u8 = (cell_mask > 0).astype(np.uint8)
    contours, _ = cv2.findContours(mask_u8, cv2.RETR_EXTERNAL, cv2.CHAIN_APPROX_SIMPLE)
    # OpenCVはBGR
    cv2.drawContours(out, contours, -1, (255, 255, 0, 255), thickness=max(1, int(thickness)))
    return out

def overlay_cyan_thick_line_from_redpng(base_rgba: np.ndarray, im00_png: Image.Image, dilate_k: int, alpha_float: float) -> np.ndarray:
    """
    Extract red guide lines from cellpose_cells_00hr.png,
    thicken them, and overlay them in cyan.
    """
    out = base_rgba.copy()
    if im00_png is None:
        return out

    red01 = extract_redline_mask_from_png(im00_png)
    if red01.sum() == 0:
        return out

    thick = dilate_mask(red01, dilate_k) > 0
    # cyan blend on those pixels
    return overlay_fill_rgba(out, thick, (0, 255, 255), alpha_float)

def load_npy_mask(p: Path):
    try:
        arr = np.load(p)
        return (arr > 0)
    except Exception:
        return None

def generate_combined(slice_dir: Path, im48_overlay: Image.Image, im00_png: Image.Image) -> Image.Image:
    """
    Generate a QC overlay image.

    im48_overlay must be either migrated_overlay_48.png
    or invaded_overlay_48.png.
    Only masks that are available are added.
    """
    if im48_overlay is None:
        return None

    base = im48_overlay.convert("RGBA")
    base_rgba = np.array(base).astype(np.float32)  # (H,W,4)

    # --- 48hr migrated fill (ONLY if migrated_mask.npy exists) ---
    mpath = slice_dir / NPY_MIGRATED
    migrated = load_npy_mask(mpath) if mpath.exists() else None
    if migrated is not None and migrated.sum() > 0:
        base_rgba = overlay_fill_rgba(base_rgba, migrated, (255, 0, 0), ALPHA_RED_FILL)

    # --- 00hr non-wound cyan fill (ONLY if wound_roi_00.npy exists) ---
    wpath = slice_dir / NPY_WOUND
    wound = load_npy_mask(wpath) if wpath.exists() else None
    if wound is not None:
        cell_side = ~wound
        if cell_side.sum() > 0:
            base_rgba = overlay_fill_rgba(base_rgba, cell_side, (0, 255, 255), ALPHA_CYAN_FILL)

    # --- 00hr cyan line ---
    cpath = slice_dir / NPY_CELL00
    cell00 = load_npy_mask(cpath) if cpath.exists() else None

    # Convert to uint8 before drawing contours.
    out_u8 = np.clip(base_rgba, 0, 255).astype(np.uint8)

    if cell00 is not None and cell00.sum() > 0:
        # Preferred: draw contours from the mask.
        out_u8 = overlay_cyan_line_from_cellmask(out_u8, cell00.astype(np.uint8), CYAN_LINE_THICKNESS)
    else:
        # Fallback: derive contours from the PNG.
        if im00_png is not None:
            out_f = out_u8.astype(np.float32)
            out_f = overlay_cyan_thick_line_from_redpng(out_f, im00_png, REDLINE_DILATE_K, ALPHA_CYAN_LINE)
            out_u8 = np.clip(out_f, 0, 255).astype(np.uint8)

    return Image.fromarray(out_u8)

def slice_sort_key(p: Path) -> int:
    m = re.search(r"-(\d{2})$", p.name)
    if m:
        return int(m.group(1))
    return 9999

# =========================
# ROI loop
# =========================
for roi_dir in sorted([p for p in BASE.iterdir() if p.is_dir()]):
    print("Processing ROI:", roi_dir.name)

    subdirs = sorted([p for p in roi_dir.iterdir() if p.is_dir()], key=slice_sort_key)
    if not subdirs:
        continue

    rows = []   # each: (im00_disp, im48_disp, im_combined)
    target_h = None
    max_w = 0

    for slice_idx, d in enumerate(subdirs, start=1):
        # --- per-slice inputs ---
        im00 = read_png_if_exists(d / IMG_00)

        im48 = None
        p48a = d / IMG_48_PRIMARY
        p48b = d / IMG_48_FALLBACK
        if p48a.exists():
            im48 = read_png_if_exists(p48a)
        elif p48b.exists():
            im48 = read_png_if_exists(p48b)

        # Determine the target image height.
        if target_h is None:
            for im in (im00, im48):
                if im is not None:
                    target_h = im.size[1]
                    break

        # Track the maximum width across all three columns.
        for im in (im00, im48):
            if im is not None:
                max_w = max(max_w, im.size[0])

        # --- combined: prefer pre-generated qc_overlay_combined.png ---
        qc_src = d / QC_COMBINED
        if qc_src.exists():
            im_combined = read_png_if_exists(qc_src)
        else:
            im_combined = generate_combined(d, im48, im00)

        # Update the maximum width using the QC image as well.
        if im_combined is not None:
            max_w = max(max_w, im_combined.size[0])

        # Store the images for this slice.
        rows.append((im00, im48, im_combined))

        # --- save slice QC to QC_candidates ---
        out_slice_png = (
            OVERLAY_SLICE_DIR
            / f"{roi_dir.name}-{slice_idx:02d}_qc.png"
        )

        rejected_slice_png = (
            QC_REJECTED_DIR
            / out_slice_png.name
        )

        # rejectedに同名ファイルがある場合は、
        # candidateへ再生成しない。
        # candidate側に古い同名ファイルが残っていれば削除する。
        if rejected_slice_png.exists():

            if out_slice_png.exists():
                out_slice_png.unlink()
                print(
                    "  Removed from candidates because it is rejected:",
                    out_slice_png.name
                )

            print(
                "  Skip candidate generation because it is rejected:",
                out_slice_png.name
            )

        else:
            if qc_src.exists():
                # copy & rename
                try:
                    shutil.copy2(qc_src, out_slice_png)
                except Exception:
                    # fallback open-save
                    if im_combined is not None:
                        im_combined.convert("RGB").save(out_slice_png)
            else:
                if im_combined is not None:
                    im_combined.convert("RGB").save(out_slice_png)

        if target_h is None:
            print("  (ALL SLICES ERROR)")
            continue

        # =========================
        # build overview canvas (3 columns x all slices)
        # =========================
        FONT_SIZE = max(12, int(target_h * FONT_RATIO))
        font = ImageFont.truetype(FONT_PATH, FONT_SIZE)

        blank = Image.new("RGB", (max_w, target_h), BG)

        W = LABEL_WIDTH + max_w * 3
        H = target_h * len(rows)

        canvas = Image.new("RGB", (W, H), BG)
        draw = ImageDraw.Draw(canvas)

        y = 0
        for idx, (im00_disp, im48_disp, im_combined) in enumerate(rows, start=1):
            label = f"{idx:02d}"
            draw.text((10, y + target_h // 2 - FONT_SIZE // 2), label, fill=FG, font=font)

            # col1: 00hr
            canvas.paste((im00_disp.convert("RGB") if im00_disp else blank), (LABEL_WIDTH, y))

            # col2: 48hr
            canvas.paste((im48_disp.convert("RGB") if im48_disp else blank), (LABEL_WIDTH + max_w, y))

            # col3: combined
            canvas.paste((im_combined.convert("RGB") if im_combined else blank), (LABEL_WIDTH + max_w * 2, y))

            y += target_h

        # title bar
        title_h = FONT_SIZE + 20
        final = Image.new("RGB", (W, H + title_h), BG)
        final.paste(canvas, (0, title_h))
        draw = ImageDraw.Draw(final)
        draw.text((10, 5), roi_dir.name, fill=FG, font=font)

        out_png = OUT_DIR / f"{roi_dir.name}_QC_overview.png"
        final.save(out_png)
        print("Saved:", out_png)

    print("=== QC OVERVIEW DONE ===")

    print(
        "\nSTEP 3 completed:"
        "\n  -> Review the QC overview PNG images."
        "\n  -> Move unsuitable slice images to QC_rejected_48hr_overlay."
        "\n  -> Continue with statistical analysis in R (STEP 4)."
    )
