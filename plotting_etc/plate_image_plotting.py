import numpy as np
import pandas as pd
from PIL import Image, ImageEnhance
import cv2
from pathlib import Path
import matplotlib.pyplot as plt

# ── Paths & data ─────────────────────────────────────────────────────────────
SCANS_DIR = Path('../../data/scans')

positions_df = pd.read_csv(SCANS_DIR / 'LinePlatePositions.csv')
corners_df   = pd.read_csv(SCANS_DIR / 'plate_corners_from_web_tool.csv')

## Claude helped with image parsing

# ── Standard plate size ───────────────────────────────────────────────────────
#
# A 96-well plate has 12 columns (A1→A12) and 8 rows (A1→H1).
# The clicked corners give A1, A12, H1, H12 in scan-pixel coords.
# We compute the average A1↔A12 distance (= 11 column spacings = STD_W)
# and A1↔H1 distance (= 7 row spacings = STD_H) across all measured plates.
# These should be identical for every plate (same scanner / resolution).
#
# MX, MY: half a well-spacing added as margin on each side so that the
# outermost wells (A1, A12, H1, H12) are not flush against the image border.

def parse_coord(s):
    x, y = str(s).split(';')
    return float(x), float(y)

widths, heights = [], []
for _, row in corners_df.iterrows():
    a1  = np.array(parse_coord(row['A1']))
    a12 = np.array(parse_coord(row['A12']))
    h1  = np.array(parse_coord(row['H1']))
    h12 = np.array(parse_coord(row['H12']))
    widths.append( (np.linalg.norm(a12 - a1)  + np.linalg.norm(h12 - h1))  / 2 )
    heights.append((np.linalg.norm(h1  - a1)  + np.linalg.norm(h12 - a12)) / 2 )

STD_W = int(round(np.mean(widths)))    # px distance A1→A12  (11 column gaps)
STD_H = int(round(np.mean(heights)))   # px distance A1→H1   (7  row    gaps)
MX    = STD_W // 22                    # half column-spacing
MY    = STD_H // 14                    # half row-spacing
FULL_W = STD_W + 2 * MX
FULL_H = STD_H + 2 * MY

"""
print(f'Per-plate measurements (n={len(widths)})')
print(f'  Width  (A1→A12): {np.mean(widths):.1f} ± {np.std(widths):.1f} px')
print(f'  Height (A1→H1 ): {np.mean(heights):.1f} ± {np.std(heights):.1f} px')
print()
print(f'Standard plate : {STD_W} × {STD_H} px')
print(f'Column spacing : {STD_W/11:.1f} px    Row spacing: {STD_H/7:.1f} px')
print(f'Margin         : {MX} × {MY} px  →  full image: {FULL_W} × {FULL_H} px')
"""

# ── Helper functions ──────────────────────────────────────────────────────────

def well_str_to_rc(well_str):
    """'C6' -> (row=2, col=5)  zero-indexed."""
    r = ord(well_str[0].upper()) - ord('A')
    c = int(well_str[1:]) - 1
    return r, c


def well_center_px(r, c):
    """Pixel (x, y) of well (r, c) in the padded full-plate image."""
    return MX + c * STD_W / 11, MY + r * STD_H / 7


# ── get_standard_plate_image ──────────────────────────────────────────────────

def get_standard_plate_image(corners_row, scans_dir=SCANS_DIR):
    """
    Perspective-warp one plate entry from a raw scan to a canonical orientation:
      A1 top-left, A12 top-right, H1 bottom-left, H12 bottom-right.

    The four clicked corners are mapped to fixed destination points with a
    half-well margin on every side, so outer wells are not at the image edge.
    Any portion of the plate that falls outside the original scan is filled
    with white (handles plates cropped by the scanner boundary).

    Parameters
    ----------
    corners_row : pd.Series
        One row from plate_corners_from_web_tool.csv
        (must have columns File, A1, A12, H1, H12).

    Returns
    -------
    PIL.Image  of size (FULL_W, FULL_H).
    """
    img = np.array(Image.open(Path(scans_dir) / corners_row['File']).convert('RGB'))

    src = np.float32([parse_coord(corners_row[k]) for k in ['A1', 'A12', 'H1', 'H12']])
    dst = np.float32([
        [MX,          MY         ],
        [MX + STD_W,  MY         ],
        [MX,          MY + STD_H ],
        [MX + STD_W,  MY + STD_H ],
    ])

    M = cv2.getPerspectiveTransform(src, dst)
    warped = cv2.warpPerspective(
        img, M, (FULL_W, FULL_H),
        borderMode=cv2.BORDER_CONSTANT, borderValue=(255, 255, 255)
    )
    return Image.fromarray(warped)


# ── get_line_image ────────────────────────────────────────────────────────────

def get_line_image(line_name, plate_type, day_start=1, day_end=30,
                   positions_df=positions_df, corners_df=corners_df,
                   scans_dir=SCANS_DIR):
    """
    Return a cropped-and-stitched image for a given evolutionary line,
    plate type, and day range.

    Wells are read left-to-right then top-to-bottom from the start well
    defined in LinePlatePositions.csv (e.g. Line1 starts at A1, so
    day 1 = A1, day 13 = B1, day 30 = C6).

    For day ranges that span multiple plate rows, each row becomes a
    horizontal strip; strips are stitched end-to-end horizontally so that
    e.g. A12 is directly adjacent to B1.  All strips share the same fixed
    height (one row-spacing); any part that falls outside the plate image
    is filled with white.

    Parameters
    ----------
    line_name  : str   e.g. 'Line1'
    plate_type : str   'B', 'F', or 'C'
    day_start  : int   first day to include (1-indexed within the line)
    day_end    : int   last  day to include (inclusive)

    Returns
    -------
    result    : PIL.Image  — stitched crop of the requested wells
    plate_img : PIL.Image  — full corrected plate (for debugging)
    """
    # ── identify plate and corners ────────────────────────────────────────
    pos = positions_df[positions_df['Line'] == line_name].iloc[0]
    plate_key = f"{pos['Plate']}_{plate_type}"
    cor = corners_df[corners_df['Plate'] == plate_key].iloc[0]

    plate_img = get_standard_plate_image(cor, scans_dir)

    # ── map each day to a (plate_row, plate_col) coordinate ───────────────
    sr, sc    = well_str_to_rc(pos['Start'])
    start_idx = sr * 12 + sc          # flat well index of day 1 on this plate

    row_cols = {}                      # plate_row -> list of plate_cols
    for day in range(day_start, day_end + 1):
        flat = start_idx + (day - 1)
        r, c = divmod(flat, 12)
        row_cols.setdefault(r, []).append(c)

    # ── crop one horizontal strip per plate row ───────────────────────────
    ww      = STD_W / 11              # column spacing (px)
    wh      = STD_H / 7              # row spacing (px)
    strip_h = int(round(wh))         # fixed height shared by all strips

    strips = []
    for r in sorted(row_cols):
        cols    = row_cols[r]
        cx0, cy = well_center_px(r, min(cols))
        cx1, _  = well_center_px(r, max(cols))

        x0 = int(max(0,      cx0 - ww / 2))
        x1 = int(min(FULL_W, cx1 + ww / 2))

        # Vertical bounds centred on this row, fixed height
        raw_y0 = int(round(cy - strip_h / 2))
        raw_y1 = raw_y0 + strip_h

        # Paste the valid portion onto a white canvas of exact size
        canvas   = Image.new('RGB', (x1 - x0, strip_h), (255, 255, 255))
        valid_y0 = max(0, raw_y0)
        valid_y1 = min(FULL_H, raw_y1)
        if valid_y0 < valid_y1:
            crop = plate_img.crop((x0, valid_y0, x1, valid_y1))
            canvas.paste(crop, (0, valid_y0 - raw_y0))
        strips.append(canvas)

    # ── stitch strips end-to-end horizontally ─────────────────────────────
    if not strips:
        return Image.new('RGB', (1, 1), (255, 255, 255)), plate_img

    total_w = sum(s.width for s in strips)
    result  = Image.new('RGB', (total_w, strip_h), (255, 255, 255))
    x = 0
    for strip in strips:
        result.paste(strip, (x, 0))
        x += strip.width

    return result, plate_img


def plot_line_scans(line_name, day_start=1, day_end=30, skip=1,
              ax=None,
              figsize=None,
              dpi=96,
              v_lw=0.5,    v_color='black',
              h_lw=1.5,    h_color='black',
              edge_lw=0,   edge_color='black',
              x_labels=False,
              y_labels=None,
              brightness=1.0,
              contrast=1.0,
              plate_types=('B', 'F', 'C'),
              positions_df=positions_df, corners_df=corners_df,
              scans_dir=SCANS_DIR):
    """
    Plot a day-range strip for `line_name` with plate types B / F / C stacked
    top-to-bottom.

    Parameters
    ----------
    line_name   : str             e.g. 'Line1'
    day_start   : int             first day shown (default 1)
    day_end     : int             last  day shown (default 30)
    skip        : int             step between days; skip=2 → days 1, 3, 5, …
    ax          : matplotlib Axes or None; if provided the plot is drawn into
                                that axes and figsize/dpi are ignored
    figsize     : (w, h) inches   or None to size figure from raw pixel dimensions
                                (only used when ax is None)
    dpi         : int             figure DPI used both to convert pixel dimensions
                                to figsize and to create the figure, so the
                                rendered image is 1:1 with the source pixels
                                when figsize=None; also controls output resolution
                                when saving with fig.savefig(..., dpi=dpi)
    v_lw        : float           line-width of vertical lines between days (0 = hide)
    v_color     : str             colour of vertical lines
    h_lw        : float           line-width of horizontal lines between plate types
    h_color     : str             colour of horizontal lines
    edge_lw     : float           line-width of border around the whole image;
                                  centred on the image edge so half overlaps the
                                  image, half extends outside (0 = no border)
    edge_color  : str             colour of border
    x_labels    : bool            if True, show day numbers along the x axis
    y_labels    : None / False    hide y axis  (default)
                  True            label rows 'B', 'F', 'C'
                  list of 3 str  custom labels for B / F / C rows
    brightness  : float           brightness multiplier applied to the composite
                                  image before display; 1.0 = unchanged,
                                  >1 = brighter, <1 = darker
    contrast    : float           contrast multiplier applied to the composite
                                  image before display; 1.0 = unchanged,
                                  >1 = more contrast, <1 = less contrast


    Returns
    -------
    fig, ax
    """
    days    = list(range(day_start, day_end + 1, skip))
    ww      = STD_W / 11
    wh      = STD_H / 7
    strip_h = int(round(wh))

    pos       = positions_df[positions_df['Line'] == line_name].iloc[0]
    sr, sc    = well_str_to_rc(pos['Start'])
    start_idx = sr * 12 + sc

    PLATE_TYPES = list(plate_types)
    strips  = {}
    x_cuts  = None

    for ptype in PLATE_TYPES:
        plate_key = f"{pos['Plate']}_{ptype}"
        cor_rows  = corners_df[corners_df['Plate'] == plate_key]

        if cor_rows.empty:
            blank_w = len(days) * int(round(ww))
            strips[ptype] = Image.new('RGB', (blank_w, strip_h), (220, 220, 220))
            continue

        plate_img = get_standard_plate_image(cor_rows.iloc[0], scans_dir)
        cuts, crops = [0], []

        for day in days:
            flat   = start_idx + (day - 1)
            r, c   = divmod(flat, 12)
            cx, cy = well_center_px(r, c)

            x0 = int(max(0,      cx - ww / 2))
            x1 = int(min(FULL_W, cx + ww / 2))

            raw_y0 = int(round(cy - strip_h / 2))
            canvas = Image.new('RGB', (x1 - x0, strip_h), (255, 255, 255))
            vy0 = max(0,      raw_y0)
            vy1 = min(FULL_H, raw_y0 + strip_h)
            if vy0 < vy1:
                canvas.paste(plate_img.crop((x0, vy0, x1, vy1)), (0, vy0 - raw_y0))

            crops.append(canvas)
            cuts.append(cuts[-1] + canvas.width)

        row_img = Image.new('RGB', (cuts[-1], strip_h), (255, 255, 255))
        for i, crop in enumerate(crops):
            row_img.paste(crop, (cuts[i], 0))
        strips[ptype] = row_img
        if x_cuts is None:
            x_cuts = cuts

    # ── stack B / F / C vertically ───────────────────────────────────────
    total_w   = max(s.width  for s in strips.values())
    total_h   = sum(s.height for s in strips.values())
    composite = Image.new('RGB', (total_w, total_h), (255, 255, 255))
    y_offsets = {}
    y = 0
    for ptype in PLATE_TYPES:
        composite.paste(strips[ptype], (0, y))
        y_offsets[ptype] = y
        y += strips[ptype].height

    # ── contrast adjustment ───────────────────────────────────────────────
    if brightness != 1.0:
        composite = ImageEnhance.Brightness(composite).enhance(brightness)
    if contrast != 1.0:
        composite = ImageEnhance.Contrast(composite).enhance(contrast)
    

    # ── figure ────────────────────────────────────────────────────────────
    if ax is None:
        if figsize is None:
            figsize = (total_w / dpi, total_h / dpi)
        _, ax = plt.subplots(figsize=figsize, dpi=dpi)

    ax.imshow(np.array(composite), aspect='auto', interpolation='nearest')

    # Hide all spines; we redraw the border explicitly below so that it
    # behaves identically to the internal lines (centred on the image edge).
    for spine in ax.spines.values():
        spine.set_visible(False)

    # ── internal vertical grid lines between days (drawn first) ───────────
    if v_lw > 0 and x_cuts:
        for xb in x_cuts[1:-1]:
            ax.axvline(xb - 0.5, color=v_color, lw=v_lw, zorder=2)

    # ── internal horizontal grid lines between plate types ────────────────
    if h_lw > 0:
        for ptype in PLATE_TYPES[1:]:
            ax.axhline(y_offsets[ptype] - 0.5, color=h_color, lw=h_lw, zorder=2)

    # ── border (drawn second, on top of internal lines) ───────────────────
    # axvline / axhline centred on the image edge means half the stroke
    # overlaps the image — same rendering model as the internal lines.
    if edge_lw > 0:
        kw = dict(color=edge_color, lw=edge_lw, zorder=3)
        ax.axvline(-0.5,          **kw)
        ax.axvline(total_w - 0.5, **kw)
        ax.axhline(-0.5,          **kw)
        ax.axhline(total_h - 0.5, **kw)

    # ── x axis: day numbers ───────────────────────────────────────────────
    if x_labels and x_cuts:
        x_centers = [(x_cuts[i] + x_cuts[i + 1]) / 2 for i in range(len(days))]
        ax.set_xticks(x_centers)
        ax.set_xticklabels([str(d) for d in days])
        ax.tick_params(axis='x', length=0, labelsize=8)
        ax.xaxis.set_visible(True)
    else:
        ax.xaxis.set_visible(False)

    # ── y axis: plate-type or custom labels ───────────────────────────────
    if y_labels is not None and y_labels is not False:
        labels    = list(PLATE_TYPES) if y_labels is True else list(y_labels)
        y_centers = [y_offsets[pt] + strips[pt].height / 2 for pt in PLATE_TYPES]
        ax.set_yticks(y_centers)
        ax.set_yticklabels(labels)
        ax.tick_params(axis='y', length=0, labelsize=9)
        ax.yaxis.set_visible(True)
    else:
        ax.yaxis.set_visible(False)

    title = f'{line_name}  ·  days {day_start}–{day_end}'
    if skip > 1:
        title += f'  (every {skip})'
    title += '  ·  B / F / C'
    ax.set_title(title, fontsize=10)

    return ax.figure, ax