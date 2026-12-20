"""Shared plotting helpers for the main figures.

Extracted verbatim from making_main_figures.ipynb so that each figure can be
built from its own notebook. Importing this module also performs the common
setup (warnings, matplotlib/seaborn defaults) and loads the data, so a figure
notebook only needs:

    from standard_plotting_functions import *
"""

import pandas as pd
import pyarrow
import numpy as np
import scipy.stats as sci_stats
import warnings

warnings.filterwarnings('ignore', category=pd.errors.PerformanceWarning)
warnings.filterwarnings('ignore', category=RuntimeWarning)
pd.options.mode.chained_assignment = None
np.seterr(divide='ignore')

import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from matplotlib.collections import LineCollection
import seaborn as sns
from collections import defaultdict
cp = sns.color_palette("colorblind")

import matplotlib.gridspec as gridspec
import matplotlib.colors as mcolors
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, ScalarFormatter

# for image stuff
from plate_image_plotting import plot_line_scans

colors = sns.color_palette('colorblind')
sns.set_palette('colorblind')

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Helvetica']
plt.rcParams['mathtext.fontset'] = 'custom'
plt.rcParams['mathtext.rm'] = 'Helvetica'
plt.rcParams['mathtext.it'] = 'Arial:italic'
plt.rcParams['mathtext.bf'] = 'Helvetica:bold'

from load_data import bc_data, samps, exclude_list, wgs_data, ompF_switch_days
pooled = bc_data['pooled']

outdir = '../../output/'

count_cols = [s for s in samps if s.startswith('Pellet-') and 'T0' not in s]
all_lines = sorted(set([s.split('-')[1] for s in samps if s.startswith('Pellet-') and 'T0' not in s]), key=lambda x: x.split('Line')[0]+x.split('Line')[-1].zfill(2))
main_lines = [i for i in all_lines if i.startswith('Line')]
control_lines = [i for i in all_lines if i.startswith('Control')]
mixed_lines = [i for i in all_lines if i.startswith('Mixed') and 'Control' not in i]
mixed_control_lines = [i for i in all_lines if i.startswith('Mixed') and 'Control' in i]


def plot_log10_frequencies(df, ax, timepoints, c='k', lw=1, alpha=0.1):
    tps = sorted([i for i in timepoints if i in df], key=lambda x: int(x.split('Day')[-1].split('_')[0]))
    times = [int(i.split('Day')[-1].split('_')[0]) for i in tps]
    y = np.array(df[tps].fillna(-5))
    all_lines = np.zeros((len(y), len(tps), 2), float)
    for j in range(len(y)):
        all_lines[j, :, 1] = y[j]
        all_lines[j, :, 0] = times
    if c == 'df_colors':
        plot_lines = LineCollection(all_lines, color=list(df['color']), alpha=alpha, linewidths=lw)
    else:
        plot_lines = LineCollection(all_lines, color=c, alpha=alpha, linewidths=lw)
    ax.add_collection(plot_lines)

# Get columns for plotting trajectories
def get_cols_for_line(line, sample_type_local):
    cols = [i for i in samps if i.startswith(f'{sample_type_local}-{line}-') and i not in exclude_list]
    cols = [f'{sample_type_local}-median-Day0'] + cols
    return cols


def get_top_barcodes(df, line, n=5, sample_type='Pellet'):
    freq_cols = [
        c for c in df.columns
        if c.startswith(f'{sample_type}-{line}-Day')
        and c.endswith('_freq')
        and c[:-5] not in exclude_list
    ]
    max_freq = df[freq_cols].max(axis=1)
    top_idx = max_freq.sort_values(ascending=False).index[:n]
    return list(df.loc[top_idx, 'Barcode'])

def format_log(x, pos):
    if x == 0:
        return 1
    else:
        return f'$10^{{{x:g}}}$'

log_freq_formatter = FuncFormatter(format_log)

def frequency_histogram(ax, vals, color, label):
    bins = [-2.5+ i*0.25 for i in range(21)] # bins must be the same for all histograms to be comparable
    weights = np.ones_like(vals)/len(vals)
    n, bin_edges, _ = ax.hist(vals, bins=bins, weights=weights, alpha=0.7, color=color, histtype='step', lw=2, label=label)
    return n, bin_edges

def plot_lysis_ratio_hist(ax=None, annotate=True, ann_fontsize=6):
    day_range = (1, 8)
    late_day_range = (30, 31)
    df = bc_data['host']
    lysis_ratios = {'all': [], 'established': [], 'winner': []}
    for line in main_lines:
        lr_cols = [f'{line}-Day{day}_log_lysis_ratio' for day in range(day_range[0], day_range[1])]
        lr_cols = [c for c in lr_cols if c in df.columns]
        lysis_ratios['all'] += list(np.nanmedian(df[lr_cols], axis=1))
        estab = df[df[f'{line}_established']]
        lysis_ratios['established'] += list(np.nanmedian(estab[lr_cols], axis=1))
        late_day_freq_cols = [f'Pellet-{line}-Day{d}_freq' for d in range(late_day_range[0], late_day_range[1])]
        late_day_freq_cols = [c for c in late_day_freq_cols if c in df.columns]
        winners = df[np.max(df[late_day_freq_cols], axis=1)>0.1]
        lysis_ratios['winner'] += list(np.nanmedian(winners[lr_cols], axis=1))

    if not ax:
        fig, ax = plt.subplots()

    label_colors = {'all': ('k', 'All BCs'), 'established': (cp[0], 'Established BCs'), 'winner': (cp[1], '"Winner" BCs')}
    hist_out = {}
    for key, (color, label) in label_colors.items():
        n, bin_edges = frequency_histogram(ax, lysis_ratios[key], color, label)
        hist_out[key] = (n, bin_edges, color, label)

    if annotate:
        #offsets = {'all': (1, 0.25), 'established': (0.04, 0.3), 'winner': (-1, 0.35)}
        for key, (n, bin_edges, color, label) in hist_out.items():
            if key == 'all':
                point_spot = (0.751, 0.15)
                offset = (1.5, 0.15)
                ha = 'left'
            else:
                peak_idx = np.argmax(n)
                peak_x = (bin_edges[peak_idx] + bin_edges[peak_idx+1]) / 2
                peak_y = n[peak_idx]+0.0001
                point_spot = (peak_x, peak_y)
                offset = (peak_x, peak_y+0.07)
                ha = 'center'
            ax.annotate(label, xy=point_spot, xytext=offset, textcoords='data', ha=ha,
                        va='center', fontsize=ann_fontsize, color=color, fontweight='bold',
                        arrowprops=dict(arrowstyle='->', color=color))

def stackplot(df, ax, line, sample_type, thresh=0.001):
    timepoints = sorted([s+'_freq' for s in samps if f'{sample_type}-{line}-' in s], key=lambda x: int(x.split('Day')[-1].split('_')[0]))
    times = [int(i.split('Day')[-1].split('_')[0]) for i in timepoints]
    tps = [i for i in timepoints if i in df]
    if len(tps)>0:
        times_use = [times[i] for i in range(len(timepoints)) if timepoints[i] in df]
        td = df[np.max(df[tps], axis=1)>thresh]
        arr = np.array(td[tps])
        ax.stackplot(times_use, arr, colors=td['color'], edgecolor='white', linewidth=0.1)


def stackplot_with_focal(df, ax, line, sample_type, focal_barcodes, thresh=0.001, other_alpha=0.3):
    if isinstance(focal_barcodes, str):
        focal_barcodes = [focal_barcodes]
    timepoints = sorted([s+'_freq' for s in samps if f'{sample_type}-{line}-' in s], key=lambda x: int(x.split('Day')[-1].split('_')[0]))
    times = [int(i.split('Day')[-1].split('_')[0]) for i in timepoints]
    tps = [i for i in timepoints if i in df]
    if len(tps) > 0:
        times_use = [times[i] for i in range(len(timepoints)) if timepoints[i] in df]
        td = df[np.max(df[tps], axis=1) > thresh].copy()

        td['is_focal'] = td['Barcode'].isin(focal_barcodes)
        td = pd.concat([td[~td['is_focal']], td[td['is_focal']]], ignore_index=True)

        arr = np.array(td[tps])
        colors_rgba = [
            mcolors.to_rgba(c, alpha=(1.0 if is_focal else other_alpha))
            for c, is_focal in zip(td['color'], td['is_focal'])
        ]
        ax.stackplot(times_use, arr, colors=colors_rgba, edgecolor='white', linewidth=0.1)

def logit_scale(ax, yrange, prefer_log=False, clip_range=(10**-5, 1-10**-5)):
    # 10^-5 clipping makes sense since we have ~1M reads, so anything below that is basically noise
    yrange = np.clip(yrange, clip_range[0], clip_range[1])
    ax.set_yscale('logit')
    log10_logit_range = (int(np.floor(np.log10(yrange[0] / (1 - yrange[0])))), int(np.ceil(np.log10(yrange[1] / (1 - yrange[1])))+1))
    ax.set_ylim(yrange)
    yticks = []
    ylabels = []
    for i in range(log10_logit_range[0], log10_logit_range[1]):
        if i < 0:
            freq = 10**i
            if i <= -3 or prefer_log:
                label = f'$10^{{{i}}}$'
            else:
                label = f'{freq:g}'
            if freq == clip_range[0]:
                label = '<'+label
        elif i == 0:
            freq = 0.5
            label = '0.5'
        else:
            freq = 1 - 10**(-i)
            if i >= 3 or prefer_log:
                label = f'$1-10^{{-{i}}}$'
            else:
                label = f'{freq:g}'
            if freq == clip_range[1]:
                label = '>'+label
        ax.axhline(freq, color='#ccc', lw=0.5, zorder=-1)
        yticks.append(freq)
        ylabels.append(label)
    ax.set_yticks(yticks, labels=ylabels)
    ax.yaxis.set_minor_locator(ticker.NullLocator())
    ax.yaxis.set_minor_formatter(ticker.NullFormatter())

def plot_host_or_phage_freq(ax, bc_type, sample_type, line, color='#333', yrange=None):
    suffix = '_freq'
    df = bc_data['pooled'][bc_data['pooled']['Barcode_type'] == bc_type]
    timepoints = [i + suffix for i in samps if i.split('-')[1] == line and i.split('-')[0] == sample_type]
    tps = sorted([i for i in timepoints if i in df], key=lambda x: int(x.split('Day')[-1].split('_')[0]))
    times = [int(i.split('Day')[-1].split('_')[0]) for i in tps]
    freq_vals = [df[t].iloc[0] for t in tps]
    ax.plot(times, freq_vals, c=color)
    yrange = (np.min(freq_vals), np.max(freq_vals))
    logit_scale(ax, yrange)

def plot_focal_bc_values(ax, df, bcs, sample_type, line, yrange=[-4, 0.1], suffix='_log10_freq_clipped', semilogy=False, clip=False):
    td = df[df['Barcode'].isin(bcs)]
    if '_log_lysis_ratio' in suffix:
        timepoints = [f'{line}-Day{d}{suffix}' for d in range(1, 31)]
    else:
        timepoints = [f'{sample_type}-{line}-Day{d}{suffix}' for d in range(1, 31)]
    tps = sorted([i for i in timepoints if i in df], key=lambda x: int(x.split('Day')[-1].split('_')[0]))
    times = [int(i.split('Day')[-1].split('_')[0]) for i in tps]
    for j, row in td.iterrows():
        if clip:
            rec = np.clip([row[t] for t in tps], yrange[0], yrange[1])
        else:
            rec = [row[t] for t in tps]
        if semilogy:
            ax.semilogy(times, rec, c=row['color'])
        else:
            ax.plot(times, rec, c=row['color'])

def combined_plot(ax, line, barcode):
    llr_color = cp[3]
    timepoints = [f'Pellet-{line}-Day{d}_freq' for d in range(1, 31)]
    tps = [i for i in timepoints if i in bc_data['host']]
    times = [int(i.split('Day')[-1].split('_')[0]) for i in tps]

    llr_timepoints = [f'{line}-Day{d}_log_lysis_ratio' for d in range(1, 31)]
    llr_tps = [i for i in llr_timepoints if i in bc_data['host']]
    llr_times = [int(i.split('Day')[-1].split('_')[0]) for i in llr_tps]
    
    bc_row = bc_data['host'][bc_data['host']['Barcode']==barcode].iloc[0]
    bc_freq = [bc_row[t] for t in tps]
    bc_llr = [bc_row[t] for t in llr_tps]

    phage_row = bc_data['pooled'][bc_data['pooled']['Barcode_type'] == 'Phage_barcode'].iloc[0]
    phage_freq = [phage_row[t] for t in tps]

    ax.semilogy(times, phage_freq, c='#333', linestyle='dashed', lw=1)
    ax.semilogy(times, bc_freq, c=bc_row['color'], lw=1)

    # make twin axis for log lysis ratio
    ax2 = ax.twinx()
    ax2.plot(llr_times, bc_llr, color=llr_color, linestyle='dotted', lw=1)
    ax2.spines["right"].set_color(llr_color)
    ax2.tick_params(axis="y", colors=llr_color)
    return ax2


def plot_bc_logfreqs(ax, df, line, sample_type, thresh=10**-5, ylim=(-5, 0.1), xlim=(0, 30), tick_fontsize=6, lw=0.5, alpha=0.3):
    cols = get_cols_for_line(line, sample_type)
    freq_cols = [i + '_log10_freq_clipped' for i in cols]
    td = df[np.max(df[[i + '_freq' for i in cols]], axis=1) > thresh].copy()
    plot_log10_frequencies(td, ax, freq_cols, c='k', lw=lw, alpha=alpha)
    ax.set_ylim(ylim)
    ax.set_xlim(xlim)
    ax.set_yticks([-4, -2, 0], labels=['$10^{-4}$', '$10^{-2}$', '1'])
    ax.tick_params(axis='both', labelsize=tick_fontsize)
    ax.xaxis.set_major_locator(ticker.MaxNLocator(integer=True))


LOGIT_SUPP_RANGE = (1e-4, 0.99)
LOGIT_SUPP_TICKS = [1e-4, 1e-3, 0.01, 0.1, 0.5, 0.9, 0.99]
LOGIT_SUPP_LABELS = ['$10^{-4}$', '$10^{-3}$', '0.01', '0.1', '0.5', '0.9', '0.99']


def apply_supp_logit_scale(ax):
    """Apply standardized 10^-4 to 0.99 logit y-scale with horizontal reference lines."""
    ax.set_yscale('logit')
    ax.set_ylim(7.5e-5, 0.9925)
    for ytick in LOGIT_SUPP_TICKS:
        ax.axhline(ytick, color='#dddddd', lw=0.45, zorder=-1)
    ax.set_yticks(LOGIT_SUPP_TICKS, labels=LOGIT_SUPP_LABELS)
    ax.yaxis.set_minor_locator(ticker.NullLocator())
    ax.yaxis.set_minor_formatter(ticker.NullFormatter())


def plot_bc_logit_with_top_colored(
    ax, df, line, sample_type, n_bcs=5, freq_thresh=1e-4, days_filter=None,
    lw_grey=0.45, alpha_grey=0.28, color_grey='#555555', lw_color=1.25
):
    """Plot barcode frequencies in grey on a 10^-4..0.99 logit scale with top-n colored on top."""
    if days_filter is not None:
        day_col = [
            (d, f'{sample_type}-{line}-Day{d}_freq')
            for d in days_filter
            if f'{sample_type}-{line}-Day{d}_freq' in df.columns
            and f'{sample_type}-{line}-Day{d}' not in exclude_list
        ]
    else:
        cols = get_cols_for_line(line, sample_type)
        day_col = []
        for c in cols:
            d = 0 if c == f'{sample_type}-median-Day0' else int(c.split('Day')[-1])
            fc = f'{c}_freq'
            if fc in df.columns:
                day_col.append((d, fc))
    day_col.sort(key=lambda x: x[0])
    if not day_col:
        apply_supp_logit_scale(ax)
        return
    days = np.array([d for d, _ in day_col], dtype=float)
    fcols = [fc for _, fc in day_col]

    arr = df[fcols].fillna(0.0).values
    keep = np.max(arr, axis=1) > freq_thresh
    arr_sub = np.clip(arr[keep], LOGIT_SUPP_RANGE[0], LOGIT_SUPP_RANGE[1])
    if len(arr_sub) > 0:
        segs = np.empty((len(arr_sub), len(fcols), 2), dtype=float)
        segs[:, :, 0] = days[None, :]
        segs[:, :, 1] = arr_sub
        lc = LineCollection(segs, colors=color_grey, linewidths=lw_grey, alpha=alpha_grey, zorder=2, rasterized=True)
        ax.add_collection(lc)

    # Top n_bcs ranked by max frequency over the plotted columns (excluding Day 0 when >0 days exist)
    rank_cols = [fc for d, fc in day_col if d > 0] or fcols
    top_idx = df[rank_cols].max(axis=1).sort_values(ascending=False).index[:n_bcs]
    for _, row in df.loc[top_idx].iterrows():
        ys = np.clip(row[fcols].fillna(0.0).values.astype(float), LOGIT_SUPP_RANGE[0], LOGIT_SUPP_RANGE[1])
        ax.plot(days, ys, color=row['color'], lw=lw_color, alpha=0.95, zorder=4)

    apply_supp_logit_scale(ax)


def plot_wgs_mutations(td, ax, seq_ids, color_map, make_legend=False, include_linestyles_in_legend=False, lw=0.5, lw_color=1):
    td = td[td['seq_id'].isin(seq_ids)]
    #print(td['gene_name'].value_counts())
    mut_cat_to_stroke_style = {
        'nonsynonymous': (['snp_nonsynonymous'], '-'),
        'IS element': (['mobile_element_insertion'], '--'),
        'Other LOF': (['small_indel', 'snp_nonsense'], ':'),
    }
    freq_cols = ['Time0_freq'] + [i for i in td if i.startswith('frequency_Day') and 'Time0' not in i]
    #print(freq_cols, len(td))
    td_rest = td[~td['gene_name'].isin(color_map)]
    for _, row in td_rest.iterrows():
        use_cols = [i for i in freq_cols if pd.notnull(row[i])]
        freqs = row[use_cols].values
        days = [0 if c == 'Time0_freq' else int(c.split('_Day')[-1]) for c in use_cols]
        # not plotting intergenic / synonymous
        for mut_cat, (cat_list, style) in mut_cat_to_stroke_style.items():
            if row['mutation_category'] in cat_list:
                ax.plot(days, freqs, color='gray', alpha=0.25, linewidth=lw, linestyle=style)
                break
        

    for gene in color_map:
        td_gene = td[td['gene_name'] == gene]
        if len(td_gene) > 0:
            for _, row in td_gene.iterrows():
                use_cols = [i for i in freq_cols if pd.notnull(row[i])]
                freqs = row[use_cols].values
                days = [0 if c == 'Time0_freq' else int(c.split('_Day')[-1]) for c in use_cols]
                # not plotting intergenic / synonymous
                for mut_cat, (cat_list, style) in mut_cat_to_stroke_style.items():
                    if row['mutation_category'] in cat_list:
                        ax.plot(days, freqs, color=color_map[gene], linewidth=lw_color, linestyle=style)
                        break

    if make_legend:
        """ # old way to have two legends
        ls_handles = [Line2D([0], [0], color='gray', linestyle=style, linewidth=2, label=mut_cat)
                      for mut_cat, (_, style) in mut_cat_to_stroke_style.items()]
        legend2 = ax.legend(handles=ls_handles, frameon=False, fontsize=7)#, loc='center left', bbox_to_anchor=(1.02, 0.15))
        ax.add_artist(legend2)
        """
        if color_map:
            legend_handles = []
            for gene in color_map:
                clean = gene.split(';')[0] + ')' if ';' in gene else gene
                if '(' in clean:
                    gene_name, rest = clean.split('(', 1)
                    lbl = rf'$\mathit{{{gene_name.strip()}}}$ ({rest}'
                else:
                    lbl = rf'$\mathit{{{clean}}}$'
                legend_handles.append(ax.plot([], [], color=color_map[gene], linewidth=2, label=lbl)[0])
            if include_linestyles_in_legend:
                legend_handles.append(Line2D([0], [0], color='gray', alpha=0, linestyle='-', linewidth=2, label='')) # empty space
                for mut_cat, (_, style) in mut_cat_to_stroke_style.items():
                    legend_handles.append(Line2D([0], [0], color='gray', linestyle=style, linewidth=2, label=mut_cat))
            
            ax.legend(handles=legend_handles, frameon=False, fontsize=6, ncol=(len(legend_handles)-1)//6 + 1, loc='center left', bbox_to_anchor=(1.02, 0.5))

    ax.set_ylim(0, 1.05)


lambda_colors = {
    'J': colors[2],
    'H': colors[3],
    'Q': colors[4],
    'ea8.5': colors[5],
    'ea22': colors[6],
    #'S': colors[6],
}

host_colors = {
    'lamB': colors[2],
    'malT': colors[3],
    'ompF': colors[4],
    'ompC': colors[5],
    'mutS': colors[8],
    'rnb': colors[7],
    'adhE': colors[6],
    'LbCpf1': colors[9],
}


def plot_line_column(subs, line, first_column=False, plot_wgs=True, plot_legend=False,
                     include_outer_label=True, draw_top_a=True, include_logit_rows=True):
    """Plot the vertical strip of panels for a single evolution line.

    `subs` is the list of axes for this column, top to bottom:
        subs[0] plate scan image
        subs[1] phage (Lysate) muller / stackplot
        subs[2] host  (Pellet) muller / stackplot
        [if include_logit_rows:]
        subs[3] phage (Lysate) log barcode frequencies
        subs[4] host  (Pellet) log barcode frequencies
        [if plot_wgs:]
        phage allele frequencies from WGS
        host  allele frequencies from WGS

    Lines without plate scans or without phage (Lysate) data simply leave those
    panels blank.

    include_outer_label : if True (the main Figure 1 layout), an extra 'A'
        label floats above the plate scan row and the panel letters start at
        'B' for the plate scan row. If False (used for supplemental figures),
        that floating label is dropped and the plate scan row is labeled 'A'
        instead, shifting every subsequent panel letter earlier by one.
    """
    try:
        if first_column:
            plot_line_scans(line, ax=subs[0], v_lw=0.1, v_color="#070404", h_lw=0.5, h_color='black', edge_lw=1, edge_color='black',
                            y_labels=[r'$\Delta FC$ - lamB', r'$\Delta BC$ - ompF', r'$\Delta BF$ - ompC'], brightness=1.3, contrast=1.5, dpi=600)
            subs[0].tick_params(axis='y', which='both', labelsize=6.0)
        else:
            plot_line_scans(line, ax=subs[0], v_lw=0.1, v_color="#070404", h_lw=0.5, h_color='black', edge_lw=1, edge_color='black',
                            brightness=1.3, contrast=1.5, dpi=600)
        subs[0].set_title(line.replace('Line', 'Line '), y=1.2, c='k', fontsize=9, fontweight='bold')
        sns.despine(ax=subs[0])
    except (IndexError, KeyError, FileNotFoundError):
        # No plate scans for this line (e.g. the control lines) - leave it blank
        subs[0].set_title(line.replace('Line', 'Line '), y=1.2, c='k', fontsize=9, fontweight='bold')
        subs[0].axis('off')

    stackplot(bc_data['phage'], subs[1], line, 'Lysate')
    stackplot(bc_data['host'], subs[2], line, 'Pellet')

    next_idx = 3
    if include_logit_rows:
        plot_bc_logit_with_top_colored(subs[3], bc_data['phage'], line, 'Lysate', n_bcs=5, lw_color=1.15)
        plot_bc_logit_with_top_colored(subs[4], bc_data['host'], line, 'Pellet', n_bcs=5, lw_color=1.15)
        next_idx = 5

    if plot_wgs and line in wgs_data:
        plot_wgs_mutations(wgs_data[line], subs[next_idx], ['Lambda_manual'], lambda_colors, make_legend=plot_legend)
        plot_wgs_mutations(wgs_data[line], subs[next_idx + 1], ['NZ_CP053604_Tn7BC', 'LbCas12LOM'], host_colors, make_legend=plot_legend, include_linestyles_in_legend=plot_legend)

    n_rows = next_idx + (2 if plot_wgs else 0)
    for s in range(1, n_rows):
        sns.despine(ax=subs[s])
        if line in ompF_switch_days:
            subs[s].axvline(ompF_switch_days[line], color='#111111', ls='--', lw=0.8, zorder=6)

    if first_column:
        if include_outer_label:
            if draw_top_a:
                subs[0].text(-0.58, 3, 'A', fontsize=10, fontweight='bold', va='top', ha='left', transform=subs[0].transAxes) # To move in illustrator
            subs[0].text(-0.58, 1.8, 'B', fontsize=10, fontweight='bold', va='top', ha='left', transform=subs[0].transAxes)
            row_letters = 'BCDEFGH'
        else:
            subs[0].text(-0.58, 1.8, 'A', fontsize=10, fontweight='bold', va='top', ha='left', transform=subs[0].transAxes)
            row_letters = 'ABCDEFG'
    for j in range(1, n_rows):
        if first_column:
            subs[j].text(-0.58, 1.2, row_letters[j], fontsize=10, fontweight='bold', va='top', ha='left', transform=subs[j].transAxes)
        subs[j].set_xlim([-0.5, 30.5])
        subs[j].tick_params(axis='both', which='both', labelsize=6.3)
        if first_column:
            pass
            #subs[j].annotate('Freq.', xy=(0, 1.2), xycoords='axes fraction', fontsize=8, ha='center', va='center')
        else:
            subs[j].tick_params(axis='both', which='both', labelleft=False)
        if j != n_rows - 1:
            subs[j].set_xticks([0, 10, 20, 30], labels=['', '', '', ''])
            subs[j].set_xlabel('')
        else:
            subs[j].set_xticks([0, 10, 20, 30])
            subs[j].set_xlabel('Day', fontsize=8)

    if include_logit_rows:
        subs[3].tick_params(axis='y', labelsize=5.5)
        subs[4].tick_params(axis='y', labelsize=5.5)

    if first_column:
        row_labels = ['Phage\nbarcode\nfrequency', 'Host\nbarcode\nfrequency']
        if include_logit_rows:
            row_labels += ['Phage\nbarcode\nfreq.', 'Host\nbarcode\nfreq.']
        if plot_wgs:
            row_labels += ['Phage\nallele\nfrequency', 'Host\nallele\nfrequency']
        for j, label in enumerate(row_labels, start=1):
            subs[j].set_ylabel(label, fontsize=7.5, rotation='horizontal', va='center', ha='right', x=-1)


def plot_mini_mullers(fig, right_gs, lines, ncols=2, panel_letter='I', short_col='right',
                      title_fontsize=5, badge_fontsize=3, letter_x=-0.5):
    """Panel I (or G): the grid of small paired phage/host muller diagrams."""
    nrows = int(np.ceil(len(lines) / ncols))
    n_empty = ncols * nrows - len(lines)
    # Build (col, row) slot order; if short_col=='left', leave bottom slot(s) of col 0 empty
    slots = []
    empty_slots = set()
    if short_col == 'left' and n_empty > 0:
        for r in range(nrows - n_empty, nrows):
            empty_slots.add((0, r))
    else:
        for r in range(nrows - n_empty, nrows):
            empty_slots.add((ncols - 1, r))

    for col in range(ncols):
        for row in range(nrows):
            if (col, row) not in empty_slots:
                slots.append((col, row))

    phage_axes, host_axes = [], []
    first_ax = None
    for line, (col, row) in zip(lines, slots):
        ax_p = fig.add_subplot(right_gs[row * 3, col])
        ax_h = fig.add_subplot(right_gs[row * 3 + 1, col])
        if first_ax is None:
            first_ax = ax_p
        stackplot(bc_data['phage'], ax_p, line, 'Lysate')
        stackplot(bc_data['host'], ax_h, line, 'Pellet')
        ax_p.set_title(line.replace('Line', 'Line '), y=0.55, c='k', fontsize=title_fontsize)
        for sub in (ax_p, ax_h):
            sub.set_xlim([-0.5, 30.5])
            sub.set_xticks([])
            sub.set_yticks([])
        if line in ompF_switch_days:
            ax_p.axvline(ompF_switch_days[line], color='#111111', ls='--', lw=0.7, zorder=6)
            ax_h.axvline(ompF_switch_days[line], color='#111111', ls='--', lw=0.7, zorder=6)
        else:
            ax_p.text(0.96, 0.92, 'never switched', transform=ax_p.transAxes, ha='right', va='top',
                      fontsize=badge_fontsize, color='red', bbox=dict(fc='white', ec='none', alpha=0.85, pad=0.8))
        phage_axes.append(ax_p)
        host_axes.append(ax_h)

    if first_ax is not None:
        first_ax.text(letter_x, 2, panel_letter, fontsize=10, fontweight='bold', va='top', ha='left', transform=first_ax.transAxes)
    return phage_axes, host_axes


def plot_lines_figure(to_plot, outname, plot_wgs=True, mini_muller_lines=None,
                      figsize=(9, 6), dpi=300, savefig_dpi=1200, include_outer_label=True,
                      top_panel_height=0.0, include_logit_rows=True,
                      mini_muller_cols=2, outer_width_ratios=(4, 1),
                      mini_muller_row_span=14, mini_muller_letter=None,
                      mini_muller_short_col='right', mini_muller_wspace=None,
                      mini_muller_hspace=0.2, mini_muller_title_fs=5,
                      mini_muller_badge_fs=3, mini_muller_letter_x=-0.5,
                      outer_wspace=0.15):
    """Build a Figure-1-style figure for an arbitrary number of lines.

    to_plot            : list of line names, one column each
    outname            : path to save to
    plot_wgs           : include the two WGS allele-frequency rows
    mini_muller_lines  : lines for the mini muller grid on the right,
                         or None to omit it entirely
    include_outer_label : see plot_line_column; True reproduces Figure 1's
                         lettering (floating 'A', plate scan row is 'B', ...).
                         Set False for supplemental figures so the plate scan
                         row is 'A' and everything shifts up one letter.
    top_panel_height   : extra height in inches reserved at the top for Panel A
                         (e.g. an external schematic PDF composited afterwards).
    include_logit_rows : include the two logit-scaled barcode frequency rows
                         (True for v1 / supps, False for Figure 1 v2).
    """
    n_rows = 3 + (2 if include_logit_rows else 0) + (2 if plot_wgs else 0)
    height_ratios = [0.5] + [1] * (n_rows - 1)
    if mini_muller_letter is None:
        mini_muller_letter = 'I' if include_logit_rows else 'G'
    if mini_muller_wspace is None:
        mini_muller_wspace = 0.36 if mini_muller_cols >= 3 else 0.3

    total_figsize = (figsize[0], figsize[1] + top_panel_height) if top_panel_height > 0 else figsize
    fig = plt.figure(figsize=total_figsize, dpi=dpi)
    ax_top = None
    if top_panel_height > 0:
        page_gs = fig.add_gridspec(2, 1, height_ratios=[top_panel_height, figsize[1]], hspace=0.06)
        ax_top = fig.add_subplot(page_gs[0])
        ax_top.axis('off')
        if mini_muller_lines:
            mm_nrows = int(np.ceil(len(mini_muller_lines) / mini_muller_cols))
            outer_gs = page_gs[1].subgridspec(20, 2, width_ratios=list(outer_width_ratios), wspace=outer_wspace)
            main_gs = outer_gs[:, 0].subgridspec(n_rows, len(to_plot), wspace=0.2, hspace=0.5, height_ratios=height_ratios)
            right_gs = outer_gs[:mini_muller_row_span, 1].subgridspec(
                3 * mm_nrows, mini_muller_cols,
                wspace=mini_muller_wspace,
                hspace=mini_muller_hspace,
                height_ratios=([1, 1, 0.25] * mm_nrows),
            )
        else:
            main_gs = page_gs[1].subgridspec(n_rows, len(to_plot), wspace=0.2, hspace=0.5, height_ratios=height_ratios)
            right_gs = None
    elif mini_muller_lines:
        mm_nrows = int(np.ceil(len(mini_muller_lines) / mini_muller_cols))
        outer_gs = fig.add_gridspec(20, 2, width_ratios=list(outer_width_ratios), wspace=outer_wspace)
        main_gs = outer_gs[:, 0].subgridspec(n_rows, len(to_plot), wspace=0.2, hspace=0.5, height_ratios=height_ratios)
        right_gs = outer_gs[:mini_muller_row_span, 1].subgridspec(
            3 * mm_nrows, mini_muller_cols,
            wspace=mini_muller_wspace,
            hspace=mini_muller_hspace,
            height_ratios=([1, 1, 0.25] * mm_nrows),
        )
    else:
        main_gs = fig.add_gridspec(n_rows, len(to_plot), wspace=0.2, hspace=0.5, height_ratios=height_ratios)
        right_gs = None

    subps = [[fig.add_subplot(main_gs[j, i]) for i in range(len(to_plot))] for j in range(n_rows)]
    for i in range(len(to_plot)):
        line = to_plot[i]
        subs = [subps[j][i] for j in range(n_rows)]
        plot_line_column(subs, line, first_column=(i == 0), plot_wgs=plot_wgs,
                         plot_legend=(i == len(to_plot)-1), include_outer_label=include_outer_label,
                         draw_top_a=(top_panel_height <= 0), include_logit_rows=include_logit_rows)

    mm_phage_axes, mm_host_axes = [], []
    if mini_muller_lines:
        mm_phage_axes, mm_host_axes = plot_mini_mullers(
            fig, right_gs, mini_muller_lines, ncols=mini_muller_cols,
            panel_letter=mini_muller_letter, short_col=mini_muller_short_col,
            title_fontsize=mini_muller_title_fs, badge_fontsize=mini_muller_badge_fs,
            letter_x=mini_muller_letter_x,
        )

    if top_panel_height > 0:
        if include_outer_label:
            fig.canvas.draw()
            bx_disp, _ = subps[0][0].transAxes.transform((-0.58, 1.8))
            bx_fig, _ = fig.transFigure.inverted().transform((bx_disp, 0))
            top_y = ax_top.get_position().y1
            fig.text(bx_fig, top_y, 'A', fontsize=10, fontweight='bold', va='top', ha='left')
    else:
        plt.subplots_adjust(hspace=0.7)

    # Save references to axes for downstream icon placement
    left_phage_rows = [1] + ([3] if include_logit_rows else []) + ([n_rows - 2] if plot_wgs else [])
    left_host_rows = [2] + ([4] if include_logit_rows else []) + ([n_rows - 1] if plot_wgs else [])
    fig._icon_axes = {
        'left_phage': [subps[r][0] for r in left_phage_rows],
        'left_host': [subps[r][0] for r in left_host_rows],
        'mm_phage': mm_phage_axes,
        'mm_host': mm_host_axes,
        'ax_top': ax_top,
    }
    fig.savefig(outname, bbox_inches='tight', dpi=savefig_dpi)
    return fig


def plot_phage_host_dynamics_panel(fig, gs_cell, line, llr_suffix='', title=None, n_bcs=5, yrange=(-4, 4)):
    """Figure 3's panel D: plate scan, total phage BC frequency, log lysis
    ratio, and host frequency, stacked vertically. The bottom two subplots
    show the top `n_bcs` host barcodes (by max Pellet frequency) for `line`.

    gs_cell is a single GridSpec cell (e.g. outer_gs[:2, 1]) that this panel's
    4 stacked rows are built into.

    Returns (ax_scans, ax_phage_top, ax_lysis, ax_freq).
    """
    host_df = bc_data['host']
    bcs = get_top_barcodes(host_df, line, n=n_bcs)

    right_gs = gs_cell.subgridspec(4, 1, height_ratios=[0.5, 0.75, 1, 1], hspace=0.5)
    ax_scans = fig.add_subplot(right_gs[0])
    ax_phage_top = fig.add_subplot(right_gs[1])
    ax_lysis = fig.add_subplot(right_gs[2])
    ax_freq = fig.add_subplot(right_gs[3])

    try:
        plot_line_scans(line, ax=ax_scans, v_lw=0.1, v_color="#070404", h_lw=0.5, h_color='black',
                         edge_lw=1, edge_color='black',
                         y_labels=[r'$\Delta FC$ - lamB', r'$\Delta BC$ - ompF', r'$\Delta BF$ - ompC'],
                         brightness=1.3, contrast=1.5, dpi=600)
        ax_scans.tick_params(axis='y', which='both', labelsize=6)
    except (IndexError, KeyError, FileNotFoundError):
        # No plate scans for this line - leave it blank
        ax_scans.axis('off')
    ax_scans.set_title(line if title is None else title, y=1.1)

    plot_host_or_phage_freq(ax_phage_top, 'Phage_barcode', 'Pellet', line, color='#333')
    ax_phage_top.set_xlim(0, 31)
    ax_phage_top.set_title('Total frequency of phage BCs in pellet data', fontsize=9, y=1.1)
    plt.setp(ax_phage_top.get_xticklabels(), visible=False)

    plot_focal_bc_values(ax_lysis, host_df, bcs, 'Pellet', line, yrange=yrange, suffix='_log_lysis_ratio'+llr_suffix, clip=True)
    ax_lysis.set_xlim(0, 31)

    # hacky yrange stuff to deal with 2 cases (main fig and supp)
    ax_lysis.set_ylim(yrange[0]-0.1, yrange[1]+0.1)
    if yrange == (-4, 4):
        ax_lysis.set_yticks([-4, -2, 0, 2, 4], labels=['≤-4', '-2', '0', '2', '≥4'])
    elif yrange == (-3, 3):
        ax_lysis.set_yticks([-2, 0, 2], labels=['-2', '0', '2'])
    ax_lysis.set_title('Log lysis ratio', fontsize=9)
    plt.setp(ax_lysis.get_xticklabels(), visible=False)

    plot_focal_bc_values(ax_freq, host_df, bcs, 'Pellet', line, suffix='_freq')
    ax_freq.set_xlim(0, 31)
    yr = (0.00001, 0.9)
    logit_scale(ax_freq, yrange=yr, prefer_log=True, clip_range=yr)
    ax_freq.set_yticks([0.001, 0.1, 0.9], labels=['$10^{-3}$', '$10^{-1}$', '0.9'])
    ax_freq.set_title('Host frequency', fontsize=9)
    ax_freq.set_xlabel('Day')

    sns.despine(ax=ax_scans)
    for ax in (ax_phage_top, ax_lysis, ax_freq):
        sns.despine(ax=ax)
        if line in ompF_switch_days:
            ax.axvline(ompF_switch_days[line], color='#111111', ls='--', lw=0.8, zorder=6)

    return ax_scans, ax_phage_top, ax_lysis, ax_freq


def plot_dynamics_panel_figure(lines, outname, llr_suffix='', n_bcs=5, figsize=None, dpi=150, savefig_dpi=1200, wspace=0.5, yrange=(-4, 4)):
    """A supplemental figure of panel-D panels side by side, one column per line."""
    if figsize is None:
        figsize = (3 * len(lines), 6)
    fig = plt.figure(figsize=figsize, dpi=dpi)
    outer_gs = fig.add_gridspec(1, len(lines), wspace=wspace)
    for i, line in enumerate(lines):
        plot_phage_host_dynamics_panel(fig, outer_gs[0, i], line, llr_suffix=llr_suffix, n_bcs=n_bcs, yrange=yrange)
    fig.savefig(outname, dpi=savefig_dpi, bbox_inches='tight')
    return fig
