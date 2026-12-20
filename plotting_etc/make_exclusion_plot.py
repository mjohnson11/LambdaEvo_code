import pandas as pd
import pyarrow
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
import seaborn as sns
import warnings

warnings.filterwarnings('ignore', category=pd.errors.PerformanceWarning)
warnings.filterwarnings('ignore', category=RuntimeWarning)
np.seterr(divide='ignore')

outdir = '../../output/'
cutoff_day = 18
stats = pd.read_csv(f'{outdir}LambdaEvo_sample_stats_and_exclusion.csv')
exclude_list = list(stats[stats['Exclude']]['Sample'])
exclude_on_reads = list(stats[stats['Exclusion_reason']=='low reads']['Sample'])
exclude_on_cc = list(stats[stats['Exclusion_reason']=='apparent gDNA cross-contamination']['Sample'])

print('loading data')
# Load data
dfs_ex = dict()
dfs_ex['all'] = pd.read_parquet(f'{outdir}LambdaEvo_classified_barcodes.parquet')
full_icols = ['Barcode', 'Barcode_type', 'Dominant_in_lysate_line']
samps = [i for i in dfs_ex['all'] if i not in full_icols and 'established' not in i]
lines = set([i.split('-')[1] for i in samps if i.startswith('Pellet') and '-T0' not in i and 'Mixed' not in i])
lines = sorted(lines, key=lambda l: int(l.split('Line')[-1]))

print('calc-ing freqs')
# initial frequency calculation
for name in dfs_ex:
  print(name)
  df = dfs_ex[name]
  for s in samps:
    df[s+'_freq'] = df[s]/np.sum(df[s])
    df[s+'_log10_freq_clipped'] = np.log10(np.clip(df[s+'_freq'], 10**-6, 1))

def plot_log10_frequencies(df, ax, timepoints, color, lw=1):
    tps = sorted([i for i in timepoints if i in df], key=lambda x: int(x.split('Day')[-1].split('_')[0]))
    times = [int(i.split('Day')[-1].split('_')[0]) for i in tps]
    df = df[np.max(df[tps], axis=1)>-4]
    y = np.array(df[tps].fillna(-6))
    all_lines = np.zeros((len(y), len(tps), 2), float)
    for j in range(len(y)):
        all_lines[j, :, 1] = y[j]
        all_lines[j, :, 0] = times

    plot_lines = LineCollection(all_lines, color=color, alpha=0.1, linewidths=lw)
    ax.add_collection(plot_lines)
    
def exclusion_plot(df, outname, suptitle='', sample_type='Pellet'):
    fig, subs = plt.subplots(5, 4, figsize=(12, 12), dpi=150, sharey=True, sharex=True, facecolor='white')
    plt.subplots_adjust(hspace=0.5, wspace=0.3)
    axes = subs.flatten()
    r = 0
    for line in lines:
        if 'Control' in line and ('phage' in suptitle or 'filtrate' in suptitle):
            continue
        
        cols = [i for i in samps if i.startswith(f'{sample_type}-{line}-') and i not in exclude_on_reads]
        
        td = df[np.max(df[[i+'_freq' for i in cols]], axis=1)>10**-5]
        ax = axes[r]
        plot_log10_frequencies(td, ax, [i+'_log10_freq_clipped' for i in cols], 'k')
        plot_log10_frequencies(td[~td[f'{line}_established']], ax, [i+'_log10_freq_clipped' for i in cols if int(i.split('Day')[-1])>=cutoff_day], 'r', lw=2)
        ax.set_title(line)
        sns.despine()
        ax.set_ylim([-6, 0])
        ax.set_xlim([0, 30])
        ax.set_yticks([-6, -4, -2, 0], labels=['$10^{-6}$', '$10^{-4}$', '$10^{-2}$', '1'])
        excluded_days = [int(i.split('Day')[-1]) for i in cols if i in exclude_on_cc]
        for day in excluded_days:
            ax.annotate('', xy=(day, -6), xytext=(day, -6.5),
                arrowprops=dict(arrowstyle='->', color='red', lw=1.5),
                annotation_clip=False)
        
        r += 1
        
    axes[17].set_xlabel('Day', x=1.1, ha='center', y=-0.2, fontsize=16)
    axes[0].text(0, 2, 'Frequency', fontsize=16, ha='center', va='center')
    fig.suptitle(suptitle)
    fig.savefig(outname, bbox_inches='tight')
    plt.close('all')
    
exclusion_plot(dfs_ex['all'], f'../../figures/Final/supp/Exclusion_plot.png', suptitle=f'Excluded timepoints and barcodes from dna extraction / library prep x-contam, all barcodes, pellet data')