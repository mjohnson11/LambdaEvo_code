"""Compute all per-population-timepoint statistics used across Figures 1-4
and write them to ../../output/population_timepoint_statistics.csv.

Usage (from anywhere):
    conda run -n basic_data_analysis_mamba python3 code/plotting_etc/compute_population_statistics.py
"""

import os
from collections import defaultdict
import numpy as np
import pandas as pd

# Ensure relative paths in load_data.py ('../../output/...') resolve cleanly
SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
os.chdir(SCRIPT_DIR)

from load_data import bc_data, ompF_switch_days  # noqa: E402

STAT_READ_THRESH = 30
TOP_BC_NUM = 1000
BENE_LOG_LIKE_RATIO_THRESH = 3.32
BENE_LFC_THRESH = 0.1
BENE_INTERVALS = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)]
DAYS = list(range(0, 31))

LINES = [f'Line{i}' for i in range(1, 18)] + [f'ControlLine{i}' for i in range(18, 21)]


def get_beneficial_barcodes(df, line_list, sample_type):
    """Identify barcodes that become significantly beneficial on any interval in BENE_INTERVALS.
    Returns dict: line -> {barcode: earliest_interval_start_day}.
    """
    bene_by_line = defaultdict(dict)
    for t1, t2 in BENE_INTERVALS:
        for line in line_list:
            col_name = f'{line}_Days_{t1}_{t2}_LFC_med_scaled'
            log_like_ratio_col = f'{line}_Days_{t1}_{t2}_LogLikeRatio_med_scaled'
            count_col = f'{sample_type}-{line}-Day{t1}' if t1 > 0 else f'{sample_type}-median-Day0'
            if col_name not in df.columns or log_like_ratio_col not in df.columns:
                continue
            tmp = df[(df[log_like_ratio_col] > BENE_LOG_LIKE_RATIO_THRESH) & (np.abs(df[col_name]) > BENE_LFC_THRESH)]
            if len(tmp[tmp[log_like_ratio_col].notnull()]) == 0:
                raw_col = f'{line}_Days_{t1}_{t2}_raw_LFC'
                if raw_col in df.columns and count_col in df.columns:
                    tmp2 = df[(df[raw_col] > BENE_LFC_THRESH) & (df[count_col] >= 10)]
                else:
                    tmp2 = df.iloc[0:0]
            else:
                tmp2 = tmp[tmp[col_name] > BENE_LFC_THRESH]
            for bc in tmp2['Barcode'].values:
                if bc not in bene_by_line[line]:
                    bene_by_line[line][bc] = t1
    return bene_by_line


def count_sig_deleterious(df, line, d):
    """Count barcodes with LogLikeRatio > 3.32 and scaled_LFC < -0.1 on interval (d, d+1)."""
    s_col = f'{line}_Days_{d}_{d+1}_LFC_med_scaled'
    log_like_ratio_col = f'{line}_Days_{d}_{d+1}_LogLikeRatio_med_scaled'
    if s_col not in df.columns or log_like_ratio_col not in df.columns:
        return pd.NA
    mask = (df[log_like_ratio_col] > BENE_LOG_LIKE_RATIO_THRESH) & (df[s_col] < -BENE_LFC_THRESH)
    return int(mask.sum())


def weighted_var(vals, weights):
    """Inverse-variance weighted variance."""
    w_mean = np.sum(vals * weights) / np.sum(weights)
    return float(np.sum(weights * np.square(vals - w_mean)) / np.sum(weights))

def simpson_diversity(df, freq_col):
    """Calculate inverse simpson's diversity index."""
    if freq_col not in df.columns:
        return np.nan
    return 1 / np.sum(df[freq_col] ** 2)


def compute_all_population_stats():
    host_df = bc_data['host']
    phage_df = bc_data['phage']
    phage_row = bc_data['pooled'][bc_data['pooled']['Barcode_type'] == 'Phage_barcode'].iloc[0]

    # Adaptive phage barcodes (Figure 2 Panels H & I)
    phage_bene = get_beneficial_barcodes(phage_df, LINES, 'Lysate')

    # Pre-computed Median_LFC (Figure 2 Panel F)
    med_df = pd.read_csv('../../output/median_lfc_estimates.csv')
    phage_med_map = {
        (r['Line'], int(r['Day_end'])): r['Median_LFC']
        for _, r in med_df[med_df['Sample_type'] == 'Lysate'].iterrows()
        if pd.notnull(r['Median_LFC'])
    }
    host_med_map = {
        (r['Line'], int(r['Day_end'])): r['Median_LFC']
        for _, r in med_df[med_df['Sample_type'] == 'Pellet'].iterrows()
        if pd.notnull(r['Median_LFC'])
    }

    rows = []
    for line in LINES:
        switch_day = ompF_switch_days.get(line, pd.NA)

        # Partially sensitive host barcode mask
        # median log_lysis_ratio_bene_ref > 1 across Days 5-10
        llr_d5_10 = [
            f'{line}-Day{d}_log_lysis_ratio_rel_to_ref_bc'
            for d in range(5, 11)
            if f'{line}-Day{d}_log_lysis_ratio_rel_to_ref_bc' in host_df.columns
        ]
        ps_mask = (host_df[llr_d5_10].median(axis=1) > 1) if llr_d5_10 else pd.Series(False, index=host_df.index)

        non_neuts = phage_bene.get(line, {})
        nn_df = phage_df[phage_df['Barcode'].isin(non_neuts)] if non_neuts else phage_df.iloc[0:0]

        for d in DAYS:
            rec = {
                'Line': line,
                'Day': d,
                'ompF_switch_day': switch_day,
                'days_to_ompF_switch': (switch_day - d) if pd.notna(switch_day) else pd.NA,
            }

            # Phage & host total / lineage frequencies
            if d == 0:
                pellet_freq_col = 'Pellet-median-Day0_freq'
                lysate_freq_col = 'Lysate-median-Day0_freq'
            else:
                pellet_freq_col = f'Pellet-{line}-Day{d}_freq'
                lysate_freq_col = f'Lysate-{line}-Day{d}_freq'
            rec['phage_total_freq_in_pellet'] = float(phage_row[pellet_freq_col]) if pellet_freq_col in phage_row.index else np.nan

            rec['phage_inverse_simpson_index'] = simpson_diversity(phage_df, lysate_freq_col)
            rec['host_inverse_simpson_index'] = simpson_diversity(host_df, pellet_freq_col)

            ph_freq_col = 'Lysate-median-Day0_freq' if d == 0 else f'Lysate-{line}-Day{d}_freq'
            if ph_freq_col in phage_df.columns and len(nn_df) > 0:
                eligible_bcs = [bc for bc, t1 in non_neuts.items() if t1 <= d]
                rec['phage_adaptive_lineages_freq'] = float(nn_df.loc[nn_df['Barcode'].isin(eligible_bcs), ph_freq_col].sum())
            else:
                rec['phage_adaptive_lineages_freq'] = np.nan

            if d >= 1 and pellet_freq_col in host_df.columns and llr_d5_10:
                rec['host_susceptible_lineages_freq'] = float(host_df.loc[ps_mask, pellet_freq_col].sum())
            else:
                rec['host_susceptible_lineages_freq'] = np.nan

            # Weighted variance in host log lysis ratio (Figure 4 Panel B)
            pcol = f'Pellet-{line}-Day{d}'
            lcol = f'Lysate-{line}-Day{d}'
            lysis_ratio_col = f'{line}-Day{d}_log_lysis_ratio'
            rec['host_log_lysis_ratio_weighted_var'] = np.nan
            if d >= 1 and pcol in host_df.columns and lcol in host_df.columns and lysis_ratio_col in host_df.columns:
                td = (
                    host_df[(host_df[pcol] >= STAT_READ_THRESH) & (host_df[lcol] >= STAT_READ_THRESH)]
                    .sort_values(by=pcol, ascending=False)
                    .iloc[:TOP_BC_NUM]
                )
                if len(td) >= 5:
                    weights = 1.0 / ((1.0 / td[pcol]) + (1.0 / td[lcol]))
                    rec['host_log_lysis_ratio_weighted_var'] = weighted_var(td[lysis_ratio_col].values, weights.values)

            # Median LFCs (Figure 2 Panel F)
            rec['phage_median_lfc'] = phage_med_map.get((line, d), np.nan)
            rec['host_median_lfc'] = host_med_map.get((line, d), np.nan)

            # Host LFC variance & median |delta LFC| (Figure 4 Panels C & D)
            raw_lfc_col = f'{line}_Days_{d}_{d+1}_raw_LFC'
            next_pcol = f'Pellet-{line}-Day{d+1}'
            rec['host_raw_lfc_weighted_var'] = np.nan
            rec['host_median_abs_delta_lfc'] = np.nan
            if d >= 1 and pcol in host_df.columns and next_pcol in host_df.columns and raw_lfc_col in host_df.columns:
                td = (
                    host_df[(host_df[pcol] >= STAT_READ_THRESH) & (host_df[next_pcol] >= STAT_READ_THRESH)]
                    .sort_values(by=pcol, ascending=False)
                    .iloc[:TOP_BC_NUM]
                )
                if len(td) >= 5:
                    weights = 1.0 / ((1.0 / td[next_pcol]) + (1.0 / td[pcol]))
                    rec['host_raw_lfc_weighted_var'] = weighted_var(td[raw_lfc_col].values, weights.values)

                    past_col, past_dt = None, None
                    for dt in (1, 2, 3):
                        cand = f'Pellet-{line}-Day{d - dt}'
                        if cand in host_df.columns:
                            past_col, past_dt = cand, dt
                            break
                    if past_col is not None:
                        tmp = (
                            td[td[past_col] >= STAT_READ_THRESH]
                            .sort_values(by=pcol, ascending=False)
                            .iloc[:TOP_BC_NUM]
                        )
                        if len(tmp) >= 5:
                            lfc_past = np.log(tmp[pcol + '_freq'] / tmp[past_col + '_freq']) / past_dt
                            rec['host_median_abs_delta_lfc'] = float(np.nanmedian(np.abs(tmp[raw_lfc_col] - lfc_past)))

            # Significantly deleterious lineage counts on (d, d+1)
            rec['host_num_sig_deleterious_compared_to_median_bc'] = count_sig_deleterious(host_df, line, d)
            rec['phage_num_sig_deleterious_compared_to_median_bc'] = count_sig_deleterious(phage_df, line, d)

            rows.append(rec)

    out_df = pd.DataFrame(rows)
    int_cols = [
        'ompF_switch_day',
        'days_to_ompF_switch',
        'host_num_sig_deleterious_compared_to_median_bc',
        'phage_num_sig_deleterious_compared_to_median_bc',
    ]
    for col in int_cols:
        out_df[col] = out_df[col].astype('Int64')
    return out_df


def main():
    out_df = compute_all_population_stats()
    out_path = '../../output/population_timepoint_statistics.csv'
    out_df.to_csv(out_path, index=False)
    print(f'Saved {out_path} with shape {out_df.shape}')
    print('Non-null counts per column:')
    print(out_df.notna().sum().to_string())


if __name__ == '__main__':
    main()
