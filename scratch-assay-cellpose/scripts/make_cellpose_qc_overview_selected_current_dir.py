#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""
Scratch Assay QC overview with selection status
(Current-directory driven version)

Run this script from the analysis run directory containing:

  ScratchAssay_Cellpose_Result/
  QC_candidates_48hr_overlay/
  QC_rejected_48hr_overlay/

Status logic:
  USED           -> exists in QC_candidates_48hr_overlay
  EXCLUDED       -> exists in QC_rejected_48hr_overlay
  NOT GENERATED  -> exists in neither

Combined image source:
  Always loaded from QC_candidates_48hr_overlay or
  QC_rejected_48hr_overlay.
  The combined image is never regenerated.

Output:
  QC_png_overview_with_selection/*.png
"""

from pathlib import Path
from PIL import Image, ImageDraw, ImageFont
import platform
import re
import sys


# =========================
# PATH SETTINGS
# =========================

# The directory from which this script is executed is treated as RUN_DIR.
RUN_DIR = Path.cwd()

BASE = RUN_DIR

QC_PASS_DIR = RUN_DIR / "QC_candidates_48hr_overlay"
QC_REJECT_DIR = RUN_DIR / "QC_rejected_48hr_overlay"
OUT_DIR = RUN_DIR / "QC_png_overview_with_selection"


# =========================
# DISPLAY SETTINGS
# =========================

LABEL_WIDTH = 240
FONT_RATIO = 0.15

BG = (255, 255, 255)
FG = (0, 0, 0)

GREEN = (0, 180, 0)
RED = (200, 0, 0)
GREY_OVERLAY = (120, 120, 120, 120)


# =========================
# HELPER FUNCTIONS
# =========================

def stop_with_error(message: str) -> None:
    """Print an error message and stop the script."""
    print()
    print("ERROR:", message)
    print("Current directory:", RUN_DIR)
    sys.exit(1)


def find_font_path() -> Path | None:
    """Return an available Arial-compatible font path."""
    candidates = []

    if platform.system() == "Windows":
        candidates.extend([
            Path("C:/Windows/Fonts/arial.ttf"),
            Path("C:/Windows/Fonts/Arial.ttf"),
        ])
    elif platform.system() == "Darwin":
        candidates.extend([
            Path("/System/Library/Fonts/Supplemental/Arial.ttf"),
            Path("/Library/Fonts/Arial.ttf"),
        ])
    else:
        candidates.extend([
            Path("/usr/share/fonts/truetype/msttcorefonts/Arial.ttf"),
            Path("/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf"),
            Path("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
        ])

    for path in candidates:
        if path.exists():
            return path

    return None


def load_font(font_path: Path | None, size: int):
    """Load a TrueType font, or fall back to Pillow's default font."""
    if font_path is not None:
        try:
            return ImageFont.truetype(str(font_path), size)
        except OSError:
            pass

    return ImageFont.load_default()


def read_png_if_exists(path: Path):
    """Load an image safely. Return None if it is absent or unreadable."""
    if not path.exists():
        return None

    try:
        with Image.open(path) as image:
            return image.convert("RGBA")
    except Exception as exc:
        print(f"WARNING: Could not open image: {path}")
        print(f"         {exc}")
        return None


def slice_sort_key(path: Path):
    """
    Sort slice directories by the final numerical suffix.

    Examples:
      sample-01 -> 1
      sample-12 -> 12
    """
    match = re.search(r"-(\d+)$", path.name)
    if match:
        return (0, int(match.group(1)))

    return (1, path.name.lower())


def get_slice_number(path: Path, fallback: int) -> int:
    """
    Obtain the slice number from a directory name.

    Falls back to its ordered position when no numerical suffix is found.
    """
    match = re.search(r"-(\d+)$", path.name)
    if match:
        return int(match.group(1))

    return fallback


def paste_centered(
    canvas: Image.Image,
    image: Image.Image | None,
    x: int,
    y: int,
    cell_width: int,
    cell_height: int,
    blank: Image.Image,
) -> None:
    """Paste an image centered within its assigned cell."""
    if image is None:
        canvas.paste(blank, (x, y))
        return

    paste_x = x + max(0, (cell_width - image.width) // 2)
    paste_y = y + max(0, (cell_height - image.height) // 2)
    canvas.paste(image, (paste_x, paste_y), image)


# =========================
# VALIDATE DIRECTORIES
# =========================

if not BASE.is_dir():
    stop_with_error(
        "ScratchAssay_Cellpose_Result was not found.\n"
        "Run this script from the run directory containing that folder."
    )

if not QC_PASS_DIR.is_dir():
    stop_with_error("QC_candidates_48hr_overlay was not found.")

if not QC_REJECT_DIR.is_dir():
    stop_with_error("QC_rejected_48hr_overlay was not found.")

OUT_DIR.mkdir(parents=True, exist_ok=True)

FONT_PATH = find_font_path()


# =========================
# BUILD QC SETS
# =========================

qc_pass_set = {
    path.stem.removesuffix("_qc")
    for path in QC_PASS_DIR.glob("*_qc.png")
}

qc_reject_set = {
    path.stem.removesuffix("_qc")
    for path in QC_REJECT_DIR.glob("*_qc.png")
}

duplicate_keys = sorted(qc_pass_set & qc_reject_set)

if duplicate_keys:
    print("WARNING: The following images exist in both QC folders.")
    print("         They will be treated as USED:")
    for key in duplicate_keys:
        print("        ", key)
    print()


# =========================
# ROI LOOP
# =========================

EXCLUDED_DIR_NAMES = {
    "QC_candidates_48hr_overlay",
    "QC_rejected_48hr_overlay",
    "QC_png_overview_with_selection",
    "ScratchAssay_Cellpose_Result_QC_png_overview",
    "ScratchAssay_Cellpose_Result_QC_png_overview_with_selection",
}

roi_dirs = sorted(
    [
        path
        for path in BASE.iterdir()
        if path.is_dir()
        and path.name not in EXCLUDED_DIR_NAMES
    ],
    key=lambda path: path.name.lower(),
)

if not roi_dirs:
    stop_with_error("No ROI directories were found in ScratchAssay_Cellpose_Result.")

print("Current run directory:", RUN_DIR)
print("Number of ROI directories:", len(roi_dirs))
print()

saved_count = 0

for roi_dir in roi_dirs:

    print("Processing ROI:", roi_dir.name)

    subdirs = sorted(
        [path for path in roi_dir.iterdir() if path.is_dir()],
        key=slice_sort_key,
    )

    if not subdirs:
        print("  Skipped: no slice directories")
        continue

    rows = []
    target_h = 0
    max_w = 0

    for position, slice_dir in enumerate(subdirs, start=1):

        slice_number = get_slice_number(slice_dir, position)
        slice_key = f"{roi_dir.name}-{slice_number:02d}"

        # --- status decision ---
        if slice_key in qc_pass_set:
            status = "USED"
            combined_path = QC_PASS_DIR / f"{slice_key}_qc.png"
        elif slice_key in qc_reject_set:
            status = "EXCLUDED"
            combined_path = QC_REJECT_DIR / f"{slice_key}_qc.png"
        else:
            status = "NOT GENERATED"
            combined_path = None

        # --- load images ---
        im00 = read_png_if_exists(slice_dir / "cellpose_cells_00hr.png")

        im48 = read_png_if_exists(slice_dir / "migrated_overlay_48.png")
        if im48 is None:
            im48 = read_png_if_exists(slice_dir / "invaded_overlay_48.png")

        im_combined = (
            read_png_if_exists(combined_path)
            if combined_path is not None
            else None
        )

        # --- determine largest image dimensions ---
        for image in (im00, im48, im_combined):
            if image is not None:
                max_w = max(max_w, image.width)
                target_h = max(target_h, image.height)

        rows.append({
            "slice_number": slice_number,
            "slice_key": slice_key,
            "status": status,
            "im00": im00,
            "im48": im48,
            "im_combined": im_combined,
        })

    if target_h == 0 or max_w == 0:
        print("  Skipped: no readable images")
        continue

    font_size = max(12, int(target_h * FONT_RATIO))
    status_font_size = max(10, int(font_size * 0.6))

    font = load_font(FONT_PATH, font_size)
    font_status = load_font(FONT_PATH, status_font_size)

    # --- dynamic status width ---
    dummy = Image.new("RGB", (10, 10))
    dummy_draw = ImageDraw.Draw(dummy)

    status_texts = ["USED", "EXCLUDED", "NOT GENERATED"]
    max_status_w = max(
        dummy_draw.textbbox((0, 0), text, font=font_status)[2]
        for text in status_texts
    )
    status_width = max_status_w + 60

    blank = Image.new("RGBA", (max_w, target_h), BG + (255,))

    canvas_width = LABEL_WIDTH + max_w * 3 + status_width
    canvas_height = target_h * len(rows)

    canvas = Image.new(
        "RGBA",
        (canvas_width, canvas_height),
        BG + (255,),
    )
    draw = ImageDraw.Draw(canvas)

    y = 0

    for row in rows:

        status = row["status"]

        # --- paste images first ---
        paste_centered(
            canvas, row["im00"],
            LABEL_WIDTH, y,
            max_w, target_h, blank,
        )

        paste_centered(
            canvas, row["im48"],
            LABEL_WIDTH + max_w, y,
            max_w, target_h, blank,
        )

        paste_centered(
            canvas, row["im_combined"],
            LABEL_WIDTH + max_w * 2, y,
            max_w, target_h, blank,
        )

        # --- grey overlay for excluded / not generated ---
        if status in {"EXCLUDED", "NOT GENERATED"}:
            overlay = Image.new(
                "RGBA",
                (canvas_width, target_h),
                GREY_OVERLAY,
            )
            canvas.alpha_composite(overlay, (0, y))

        # Redraw text after overlay so labels remain clear.
        draw = ImageDraw.Draw(canvas)

        slice_label = f'{row["slice_number"]:02d}'

        label_bbox = draw.textbbox((0, 0), slice_label, font=font)
        label_height = label_bbox[3] - label_bbox[1]

        draw.text(
            (10, y + (target_h - label_height) // 2),
            slice_label,
            fill=FG,
            font=font,
        )

        status_bbox = draw.textbbox((0, 0), status, font=font_status)
        status_height = status_bbox[3] - status_bbox[1]

        text_x = LABEL_WIDTH + max_w * 3 + 20
        text_y = y + (target_h - status_height) // 2

        status_color = GREEN if status == "USED" else RED

        draw.text(
            (text_x, text_y),
            status,
            fill=status_color,
            font=font_status,
        )

        y += target_h

    # --- add title area ---
    title_h = font_size + 20

    final = Image.new(
        "RGBA",
        (canvas_width, canvas_height + title_h),
        BG + (255,),
    )
    final.paste(canvas, (0, title_h), canvas)

    final_draw = ImageDraw.Draw(final)
    final_draw.text(
        (10, 5),
        roi_dir.name,
        fill=FG,
        font=font,
    )

    out_png = OUT_DIR / f"{roi_dir.name}_QC_overview_with_selection.png"
    final.convert("RGB").save(out_png)

    saved_count += 1
    print("  Saved:", out_png)

print()
print("=== QC OVERVIEW WITH SELECTION DONE ===")
print("Output directory:", OUT_DIR)
print("Number of overview images saved:", saved_count)
