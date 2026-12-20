#!/usr/bin/env python3
"""Build static JSON payloads and plaque scan images for code/coevolution_browser/.

Run with:
    conda run -n basic_data_analysis_mamba python code/coevolution_browser/build_data.py
"""

import json
import os
import shutil
import sys
import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SCRIPT_DIR, '..', '..'))
PLOTTING_DIR = os.path.join(REPO_ROOT, 'code', 'plotting_etc')
OUTPUT_DIR = os.path.join(REPO_ROOT, 'output')
DATA_DIR = os.path.join(SCRIPT_DIR, 'data')
SCANS_OUT_DIR = os.path.join(DATA_DIR, 'scans')
ASSETS_OUT_DIR = os.path.join(SCRIPT_DIR, 'assets')
SVG_SRC_DIR = os.path.join(PLOTTING_DIR, 'svg_assets')
EXISTING_SCANS_DIR = os.path.join(PLOTTING_DIR, 'combined_browser', 'data', 'scans')

os.makedirs(SCANS_OUT_DIR, exist_ok=True)
os.makedirs(ASSETS_OUT_DIR, exist_ok=True)

# Copy organism SVG icons into local assets/ so the browser folder is self-contained
for svg_name in ('bacteria2.svg', 'phage2.svg'):
    src_svg = os.path.join(SVG_SRC_DIR, svg_name)
    dst_svg = os.path.join(ASSETS_OUT_DIR, svg_name)
    if os.path.exists(src_svg):
        shutil.copy2(src_svg, dst_svg)

# Must run with CWD = PLOTTING_DIR so standard_plotting_functions / load_data relative paths resolve
sys.path.insert(0, PLOTTING_DIR)
os.chdir(PLOTTING_DIR)
from standard_plotting_functions import (
    bc_data,
    control_lines,
    exclude_list,
    main_lines,
    ompF_switch_days,
    plot_line_scans,
    samps,
    wgs_data,
)

host_df = bc_data['host']
phage_df = bc_data['phage']
pooled_df = bc_data['pooled']

# Precompute hex color lookup dicts
host_color_map = {
    str(bc): mcolors.to_hex(c)
    for bc, c in zip(host_df['Barcode'], host_df['color'])
}
phage_color_map = {
    str(bc): mcolors.to_hex(c)
    for bc, c in zip(phage_df['Barcode'], phage_df['color'])
}

# Line ordering (numerical)
FOCAL_LINES = ['Line3', 'Line9', 'Line11', 'Line12', 'Line14', 'Line16']
EXTRA_COEVO_LINES = sorted(
    [l for l in main_lines if l not in FOCAL_LINES],
    key=lambda s: int(s.replace('Line', '')),
)
CTRL_LINES = sorted(
    control_lines,
    key=lambda s: int(s.replace('ControlLine', '')),
)

# 1. Load putative driver mutation <-> barcode associations (exact Barcode strings, no _doubleBC_ splitting)
def load_associations():
    assocs = []
    sources = [
        ('host', os.path.join(OUTPUT_DIR, 'host_putative_driver_mutation_barcode_associations.csv')),
        ('phage', os.path.join(OUTPUT_DIR, 'phage_putative_driver_mutation_barcode_associations.csv')),
    ]
    for kind, path in sources:
        adf = pd.read_csv(path)
        for _, r in adf.iterrows():
            r2_raw = r.get('r2_1to1')
            r2_val = None
            if pd.notnull(r2_raw):
                try:
                    fval = float(r2_raw)
                    if np.isfinite(fval):
                        r2_val = round(fval, 4)
                    else:
                        r2_val = str(r2_raw)
                except (ValueError, TypeError):
                    r2_val = str(r2_raw)
            assocs.append({
                'kind': kind,
                'line': str(r['Line']),
                'mutId': str(r['mutId']),
                'gene': str(r['gene']) if pd.notnull(r.get('gene')) else '',
                'bc': str(r['Barcode']),
                'r2': r2_val,
            })
    return assocs


associations = load_associations()
assoc_bcs_by_line_kind = {}
for a in associations:
    key = (a['line'], a['kind'])
    assoc_bcs_by_line_kind.setdefault(key, set()).add(a['bc'])

print(f"Loaded {len(associations)} mutation-barcode associations.")

# 2. Keep existing local scan PNGs, else copy from combined_browser, else render via plot_line_scans
all_coevo_lines = sorted(main_lines, key=lambda s: int(s.replace('Line', '')))
have_all_local = all(
    os.path.exists(os.path.join(SCANS_OUT_DIR, f'{line}.png'))
    for line in all_coevo_lines
)
have_all_existing = all(
    os.path.exists(os.path.join(EXISTING_SCANS_DIR, f'{line}.png'))
    for line in all_coevo_lines
)
if have_all_local:
    print("All 17 plaque scan PNGs already present in data/scans/.")
elif have_all_existing:
    print("Copying 17 plaque scan PNGs from combined_browser/data/scans/...")
    for line in all_coevo_lines:
        shutil.copy2(
            os.path.join(EXISTING_SCANS_DIR, f'{line}.png'),
            os.path.join(SCANS_OUT_DIR, f'{line}.png'),
        )
else:
    print("Rendering 17 plaque scan PNGs with plot_line_scans...")
    for line in all_coevo_lines:
        out_png = os.path.join(SCANS_OUT_DIR, f'{line}.png')
        fig, ax = plt.subplots(figsize=(3.2, 0.65), dpi=300)
        plot_line_scans(
            line, ax=ax, v_lw=0.25, v_color="#070404", h_lw=0.7, h_color='black',
            edge_lw=1.0, edge_color='black', brightness=1.3, contrast=1.5, dpi=300,
        )
        ax.set_title('')
        fig.subplots_adjust(left=0, right=1, top=1, bottom=0)
        fig.savefig(out_png, dpi=300, bbox_inches='tight', pad_inches=0.01)
        plt.close(fig)

# 3. Helper functions for each row
phage_row_pooled = pooled_df[pooled_df['Barcode_type'] == 'Phage_barcode'].iloc[0]


def format_line_label(line):
    if line.startswith('ControlLine'):
        return line.replace('ControlLine', 'Control Line ')
    return line.replace('Line', 'Line ')


def get_day_freq_cols(df, line, sample_type, include_day0=True):
    pairs = []
    if include_day0:
        d0_col = f'{sample_type}-median-Day0_freq'
        if d0_col in df.columns:
            pairs.append((0, d0_col))
    for d in range(1, 31):
        s_name = f'{sample_type}-{line}-Day{d}'
        f_col = f'{s_name}_freq'
        if s_name in samps and s_name not in exclude_list and f_col in df.columns:
            pairs.append((d, f_col))
    pairs.sort(key=lambda x: x[0])
    return pairs


def build_muller_data(df, line, sample_type, used_bcs, thresh=1e-3):
    pairs = get_day_freq_cols(df, line, sample_type, include_day0=True)
    if not pairs:
        return {'days': [], 'layers': []}
    days = [d for d, _ in pairs]
    fcols = [c for _, c in pairs]

    arr_all = np.nan_to_num(df[fcols].to_numpy(dtype=float), nan=0.0)
    mask = np.max(arr_all, axis=1) > thresh
    bcs = df.loc[mask, 'Barcode'].astype(str).to_numpy()
    arr = arr_all[mask]

    layers = []
    cum = np.zeros(len(days), dtype=float)
    for i in range(len(bcs)):
        bc = bcs[i]
        used_bcs.add(bc)
        vals = arr[i]
        y0 = cum.copy()
        y1 = cum + vals
        cum = y1
        layers.append({
            'bc': bc,
            'y0': [round(float(x), 5) for x in y0],
            'y1': [round(float(x), 5) for x in y1],
            'freqs': [round(float(x), 5) for x in vals],
        })
    return {'days': days, 'layers': layers}


def build_freq_series(df, line, sample_type, used_bcs, force_bcs=None, thresh=1e-4, ndigits=6):
    pairs = get_day_freq_cols(df, line, sample_type, include_day0=True)
    if not pairs:
        return {'days': [], 'series': []}
    days = [d for d, _ in pairs]
    fcols = [c for _, c in pairs]
    day_gt0_idx = [i for i, d in enumerate(days) if d > 0]
    if not day_gt0_idx:
        day_gt0_idx = list(range(len(days)))

    arr_raw = df[fcols].to_numpy(dtype=float)
    arr_zero = np.nan_to_num(arr_raw, nan=0.0)
    max_gt0 = np.max(arr_zero[:, day_gt0_idx], axis=1)

    keep = max_gt0 > thresh
    if force_bcs:
        force_mask = df['Barcode'].astype(str).isin(force_bcs).to_numpy()
        keep = keep | force_mask

    idx = np.flatnonzero(keep)
    # Sort ascending by max frequency so highest-abundance barcodes draw last (on top)
    order = idx[np.argsort(max_gt0[idx], kind='mergesort')]

    bcs_all = df['Barcode'].astype(str).to_numpy()
    series = []
    for i in order:
        bc = bcs_all[i]
        used_bcs.add(bc)
        row_vals = arr_raw[i]
        ys = [
            round(float(v), ndigits) if np.isfinite(v) else None
            for v in row_vals
        ]
        series.append({'bc': bc, 'ys': ys})
    return {'days': days, 'series': series}


def build_host_lysis_series(df, line, used_bcs, force_bcs=None):
    lr_pairs = []
    for d in range(1, 31):
        c = f'{line}-Day{d}_log_lysis_ratio'
        if c in df.columns:
            lr_pairs.append((d, c))
    if not lr_pairs:
        return {'days': [], 'series': []}
    days = [d for d, _ in lr_pairs]
    lcols = [c for _, c in lr_pairs]

    # Rank by max pellet freq over non-excluded days > 0 so dominant host lineages draw on top
    p_pairs = get_day_freq_cols(df, line, 'Pellet', include_day0=False)
    if p_pairs:
        pcols = [c for _, c in p_pairs]
        rank_vals = np.max(np.nan_to_num(df[pcols].to_numpy(dtype=float), nan=0.0), axis=1)
    else:
        rank_vals = np.zeros(len(df), dtype=float)

    arr_raw = df[lcols].to_numpy(dtype=float)
    n_finite = np.sum(np.isfinite(arr_raw), axis=1)
    keep = n_finite >= 2
    if force_bcs:
        force_mask = (df['Barcode'].astype(str).isin(force_bcs).to_numpy()) & (n_finite >= 1)
        keep = keep | force_mask

    idx = np.flatnonzero(keep)
    order = idx[np.argsort(rank_vals[idx], kind='mergesort')]

    bcs_all = df['Barcode'].astype(str).to_numpy()
    series = []
    for i in order:
        bc = bcs_all[i]
        used_bcs.add(bc)
        row_vals = arr_raw[i]
        ys = [
            round(float(v), 4) if np.isfinite(v) else None
            for v in row_vals
        ]
        series.append({'bc': bc, 'ys': ys})
    return {'days': days, 'series': series}


def build_wgs_split(line, is_control):
    if line not in wgs_data:
        return None, None
    wdf = wgs_data[line]
    days = sorted([
        int(c[len('frequency_Day'):])
        for c in wdf.columns
        if c.startswith('frequency_Day') and c[len('frequency_Day'):].isdigit()
    ])
    phage_rows = []
    host_rows = []
    for _, r in wdf.iterrows():
        seq_id = str(r.get('seq_id', ''))
        freqs = {}
        t0 = r.get('Time0_freq', np.nan)
        if pd.notnull(t0) and np.isfinite(t0):
            freqs['0'] = round(float(t0), 4)
        for d in days:
            col = f'frequency_Day{d}'
            if col in wdf.columns and pd.notnull(r[col]) and np.isfinite(r[col]):
                freqs[str(d)] = round(float(r[col]), 4)
        item = {
            'mutId': str(r.get('mutId', '')),
            'seq_id': seq_id,
            'position': int(r['position']) if pd.notnull(r.get('position')) else 0,
            'type': str(r.get('type', '')),
            'size': str(r.get('size', '')) if pd.notnull(r.get('size')) else '',
            'aa_ref_seq': str(r.get('aa_ref_seq', '')) if pd.notnull(r.get('aa_ref_seq')) else '',
            'aa_new_seq': str(r.get('aa_new_seq', '')) if pd.notnull(r.get('aa_new_seq')) else '',
            'gene_name': str(r.get('gene_name', '')) if pd.notnull(r.get('gene_name')) else '',
            'gene_product': str(r.get('gene_product', '')) if pd.notnull(r.get('gene_product')) else '',
            'locus_tag': str(r.get('locus_tag', '')) if pd.notnull(r.get('locus_tag')) else '',
            'mutation_category': str(r.get('mutation_category', '')) if pd.notnull(r.get('mutation_category')) else '',
            'in_homologous_segment': str(r.get('in_homologous_segment', '')) if pd.notnull(r.get('in_homologous_segment')) else '',
            'freqs': freqs,
        }
        if seq_id == 'Lambda_manual':
            phage_rows.append(item)
        elif seq_id in ('NZ_CP053604_Tn7BC', 'LbCas12LOM'):
            host_rows.append(item)

    wgs_phage = None if is_control else {'days': days, 'rows': phage_rows}
    wgs_host = {'days': days, 'rows': host_rows}
    return wgs_phage, wgs_host


def build_lines_bundle(line_keys, include_associations=False):
    used_host_bcs = set()
    used_phage_bcs = set()
    lines_out = []

    for line in line_keys:
        is_control = line.startswith('ControlLine')
        force_host = assoc_bcs_by_line_kind.get((line, 'host'), set())
        force_phage = assoc_bcs_by_line_kind.get((line, 'phage'), set())

        if is_control:
            total_phage = {'days': [], 'freqs': []}
            phage_muller = {'days': [], 'layers': []}
            phage_pellet_muller = {'days': [], 'layers': []}
            host_lysate_muller = {'days': [], 'layers': []}
            phage_freq = {'days': [], 'series': []}
            host_lysis = {'days': [], 'series': []}
            scan_img = None
        else:
            p_tps = sorted(
                [
                    s + '_freq'
                    for s in samps
                    if s.split('-')[1] == line
                    and s.split('-')[0] == 'Pellet'
                    and s not in exclude_list
                    and (s + '_freq') in pooled_df.columns
                ],
                key=lambda x: int(x.split('Day')[-1].split('_')[0]),
            )
            p_days = [int(t.split('Day')[-1].split('_')[0]) for t in p_tps]
            p_freqs = [round(float(phage_row_pooled[t]), 7) for t in p_tps]
            total_phage = {'days': p_days, 'freqs': p_freqs}
            phage_muller = build_muller_data(phage_df, line, 'Lysate', used_phage_bcs, thresh=1e-3)
            phage_pellet_muller = build_muller_data(phage_df, line, 'Pellet', used_phage_bcs, thresh=1e-3)
            host_lysate_muller = build_muller_data(host_df, line, 'Lysate', used_host_bcs, thresh=1e-3)
            phage_freq = build_freq_series(
                phage_df, line, 'Lysate', used_phage_bcs, force_bcs=force_phage, thresh=1e-4, ndigits=6
            )
            host_lysis = build_host_lysis_series(host_df, line, used_host_bcs, force_bcs=force_host)
            scan_img = f'data/scans/{line}.png'

        host_muller = build_muller_data(host_df, line, 'Pellet', used_host_bcs, thresh=1e-3)
        host_freq = build_freq_series(
            host_df, line, 'Pellet', used_host_bcs, force_bcs=force_host, thresh=1e-4, ndigits=6
        )
        wgs_phage, wgs_host = build_wgs_split(line, is_control=is_control)

        lines_out.append({
            'key': line,
            'label': format_line_label(line),
            'isControl': is_control,
            'ompFSwitchDay': int(ompF_switch_days[line]) if line in ompF_switch_days else None,
            'scanImg': scan_img,
            'totalPhageFreq': total_phage,
            'phageMuller': phage_muller,
            'phagePelletMuller': phage_pellet_muller,
            'hostMuller': host_muller,
            'hostLysateMuller': host_lysate_muller,
            'phageFreq': phage_freq,
            'hostFreq': host_freq,
            'hostLysis': host_lysis,
            'wgsPhage': wgs_phage,
            'wgsHost': wgs_host,
        })

    bundle = {
        'lines': lines_out,
        'barcodeColors': {
            'host': {bc: host_color_map.get(bc, '#808080') for bc in sorted(used_host_bcs)},
            'phage': {bc: phage_color_map.get(bc, '#808080') for bc in sorted(used_phage_bcs)},
        },
    }
    if include_associations:
        bundle['associations'] = associations
    return bundle


print(f"Building focal bundle ({len(FOCAL_LINES)} lines): {FOCAL_LINES}...")
focal_bundle = build_lines_bundle(FOCAL_LINES, include_associations=True)
focal_path = os.path.join(DATA_DIR, 'focal_data.json')
with open(focal_path, 'w') as f:
    json.dump(focal_bundle, f, separators=(',', ':'))
focal_mb = os.path.getsize(focal_path) / (1024 * 1024)
print(
    f"Wrote {focal_path} ({focal_mb:.2f} MB) | "
    f"host BCs: {len(focal_bundle['barcodeColors']['host'])}, "
    f"phage BCs: {len(focal_bundle['barcodeColors']['phage'])}"
)

extra_keys = EXTRA_COEVO_LINES + CTRL_LINES
print(f"Building extra bundle ({len(extra_keys)} lines): {extra_keys}...")
extra_bundle = build_lines_bundle(extra_keys, include_associations=False)
extra_path = os.path.join(DATA_DIR, 'extra_lines_data.json')
with open(extra_path, 'w') as f:
    json.dump(extra_bundle, f, separators=(',', ':'))
extra_mb = os.path.getsize(extra_path) / (1024 * 1024)
print(
    f"Wrote {extra_path} ({extra_mb:.2f} MB) | "
    f"host BCs: {len(extra_bundle['barcodeColors']['host'])}, "
    f"phage BCs: {len(extra_bundle['barcodeColors']['phage'])}"
)

# Sanity checks
l16 = next(x for x in focal_bundle['lines'] if x['key'] == 'Line16')
dbc = 'GTAGAAAATGATTCTAATTA_doubleBC_TGATTCAATGGAACTCAGGG'
in_l16_pf = any(s['bc'] == dbc for s in l16['phageFreq']['series'])
in_l16_pm = any(l['bc'] == dbc for l in l16['phageMuller']['layers'])
in_assoc = sum(1 for a in focal_bundle['associations'] if a['bc'] == dbc)
print(f"Double-BC check ({dbc}): in Line16 phageFreq={in_l16_pf}, phageMuller={in_l16_pm}, associations={in_assoc}")

# Quick summary of WGS rows per line
for bname, b in [('focal', focal_bundle), ('extra', extra_bundle)]:
    for line_obj in b['lines']:
        wp = len(line_obj['wgsPhage']['rows']) if line_obj['wgsPhage'] is not None else None
        wh = len(line_obj['wgsHost']['rows']) if line_obj['wgsHost'] is not None else None
        if wp is not None or wh is not None:
            print(f"  [{bname}] {line_obj['key']}: phageFreq={len(line_obj['phageFreq']['series'])}, hostFreq={len(line_obj['hostFreq']['series'])}, hostLysis={len(line_obj['hostLysis']['series'])}, wgsPhage={wp}, wgsHost={wh}")
