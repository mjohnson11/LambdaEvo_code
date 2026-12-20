import pandas as pd
import numpy as np
import warnings

warnings.filterwarnings('ignore', category=pd.errors.PerformanceWarning)
warnings.filterwarnings('ignore', category=RuntimeWarning)
pd.options.mode.chained_assignment = None
np.seterr(divide='ignore')

outdir = '../../output/'

# FOR LOADING DATA
# can import bc_data and wgs_data (To-do)

all = pd.read_parquet(f'{outdir}LambdaEvo_classified_barcodes_after_exclusion.parquet')
full_icols = ['Barcode', 'Barcode_type', 'Dominant_in_lysate_line']
samps = [i for i in all if i not in full_icols and 'established' not in i]
# assert that Barcode_type is never null (important for frequency calculations to be right)
assert len(all) == len(all[all['Barcode_type'].notnull()])
pooled = all[['Barcode_type']+samps].groupby('Barcode_type').sum().reset_index()

bc_data = {
    'host': pd.read_parquet(f'{outdir}host_with_LFCs.parquet'),
    'phage': pd.read_parquet(f'{outdir}phage_with_LFCs.parquet'),
    'pooled': pooled
}

bc_color_dict = {i[0]: i[1] for i in np.array(pd.read_parquet('../LambdaEvoPipeline/metadata/color_1_29_26.parquet')[['Barcode', 'color']])}
# This is a custom color palette, with a fallback to the old programmatically assigned colors (1_29_26 file)
muller_color_df =  pd.read_csv('../LambdaEvoPipeline/metadata/muller_colour_key.csv')
muller_color_df = muller_color_df[muller_color_df['tier']==1]
bc_color_dict_better = {i[0]: i[1] for i in np.array(muller_color_df[['barcode', 'colour']])}
for name in bc_data:
    df = bc_data[name]
    if name != 'pooled':
        df['color'] = df['Barcode'].map(lambda bc: bc_color_dict_better.get(bc, bc_color_dict.get(bc, (0.5, 0.5, 0.5))))
    df['Total_Reads'] = df[samps].sum(axis=1)
    for s in samps:
        df[s+'_freq'] = df[s]/np.sum(df[s])
        df[s+'_log10_freq_clipped'] = np.log10(np.clip(df[s+'_freq'], 10**-6, 1))
    # excluding Pellet-1-T0 because it has bad correlations with the others
    df['Pellet-median-Day0_freq'] = np.median(df[['Pellet-2-T0_freq', 'Pellet-3-T0_freq', 'Pellet-4-T0_freq']], axis=1)
    df['Lysate-median-Day0_freq'] = np.median(df[['Lysate-1-T0_freq', 'Lysate-2-T0_freq', 'Lysate-3-T0_freq', 'Lysate-4-T0_freq']], axis=1)
    df['Pellet-sum-Day0'] = np.sum(df[['Pellet-2-T0', 'Pellet-3-T0', 'Pellet-4-T0']], axis=1)
    df['Lysate-sum-Day0'] = np.sum(df[['Lysate-1-T0', 'Lysate-2-T0', 'Lysate-3-T0', 'Lysate-4-T0']], axis=1)
    df['Pellet-median-Day0_log10_freq_clipped'] = np.log10(np.clip(df['Pellet-median-Day0_freq'], 10**-6, 1))
    df['Lysate-median-Day0_log10_freq_clipped'] = np.log10(np.clip(df['Lysate-median-Day0_freq'], 10**-6, 1))

stats = pd.read_csv(f'{outdir}LambdaEvo_sample_stats_and_exclusion.csv')
exclude_list = list(stats[stats['Exclude']]['Sample'])


def t0_freq(row):
    if row['seq_id'] == 'Lambda_manual':
        return row['frequency_DayLysate-LambdaTime0-1'] if pd.notnull(row['frequency_DayLysate-LambdaTime0-1']) else 0
    else:
        if pd.notnull(row['frequency_DayPellet-HostTime0-1']) or pd.notnull(row['frequency_DayPellet-HostTime0-2']):
            return np.nanmean([row['frequency_DayPellet-HostTime0-1'], row['frequency_DayPellet-HostTime0-2']])
        else:
            return 0

wgs_lines = ['Line3', 'Line9', 'Line11', 'Line12', 'Line14', 'Line16', 'ControlLine18', 'MixedLine1', 'MixedLine2', 'MixedLine3']
wgs_data = {l: pd.read_csv(f'{outdir}processed_mutations/{l}_mutations_filtered_merged.tsv', sep='\t') for l in wgs_lines}
for l in wgs_lines:
    wgs_data[l]['Time0_freq'] = wgs_data[l].apply(t0_freq, axis=1)

# From plating during the experiment, first day seeing ompF plaques
ompF_switch_days_daily_plating = {'Line1': 17, 'Line2': 25, 'Line3': 25, 'Line4': 25, 'Line5': 30, 'Line6': 29, 
                    'Line7': 27, 'Line8': 25, 'Line10': 17, 'Line11': 22, 'Line14': 20, 
                    'Line15': 20, 'Line16': 20, 'Line17': 19}

# From plating stocks at the end of the experiment, first day seeing ompF plaques
ompF_switch_days_endpoint_plating = {'Line1': 16, 'Line2': 25, 'Line3': 25, 'Line4': 25, 'Line6': 28, 
                    'Line7': 27, 'Line10': 16, 'Line11': 21, 'Line14': 21, 
                    'Line15': 20, 'Line16': 21, 'Line17': 20}

# If the observations are different (usually by one day), take the minimum
ompF_switch_days = {}
for line in set(ompF_switch_days_daily_plating.keys()).union(set(ompF_switch_days_endpoint_plating.keys())):
    ompF_switch_days[line] = min([d[line] for d in [ompF_switch_days_daily_plating, ompF_switch_days_endpoint_plating] if line in d])