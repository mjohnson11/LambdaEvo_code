import pandas as pd
import numpy as np

outdir = '../../../output/'

print('loading data')
# Load data
dfs = dict()
dfs['all'] = pd.read_parquet(f'{outdir}LambdaEvo_classified_barcodes.parquet')
full_icols = ['Barcode', 'Barcode_type', 'Dominant_in_lysate_line']
samps = [i for i in dfs['all'] if i not in full_icols and 'established' not in i]
lines = set([i.split('-')[1] for i in samps if i.startswith('Pellet') and '-T0' not in i and 'Mixed' not in i])
lines = sorted(lines, key=lambda l: int(l.split('Line')[-1]))

# host and phage only dfs
dfs['host'] = pd.read_parquet(f'{outdir}LambdaEvo_classified_barcodes_host_only.parquet')
dfs['phage'] = pd.read_parquet(f'{outdir}LambdaEvo_classified_barcodes_phage_only.parquet') 

mat = []
for line in lines:
    for day in [20, 26, 29]:
        lys_col = f'Lysate-{line}-Day{day}'
        pel_col = f'Pellet-{line}-Day{day}'
        tmp = [line, day]
        if lys_col in dfs['all']:
            tmp += [np.sum(dfs['all'][lys_col]), np.sum(dfs['host'][lys_col]), np.sum(dfs['phage'][lys_col])]
            tmp += [np.sum(dfs['all'][dfs['all'][f'{line}_established']][lys_col]), 
                    np.sum(dfs['host'][dfs['host'][f'{line}_established']][lys_col]), 
                    np.sum(dfs['phage'][dfs['phage'][f'{line}_established']][lys_col])]
        else:
            tmp += [0, 0, 0, 0, 0, 0]
        tmp += [np.sum(dfs['all'][pel_col]), np.sum(dfs['host'][pel_col]), np.sum(dfs['phage'][pel_col])]
        tmp += [np.sum(dfs['all'][dfs['all'][f'{line}_established']][pel_col]), 
                np.sum(dfs['host'][dfs['host'][f'{line}_established']][pel_col]), 
                np.sum(dfs['phage'][dfs['phage'][f'{line}_established']][pel_col])]
        mat.append(tmp)


stats = pd.DataFrame(mat, columns=['Line', 'Day', 'Lysate_all', 'Lysate_host', 'Lysate_phage', 'Lysate_all_established', 'Lysate_host_established', 'Lysate_phage_established',
                                   'Pellet_all', 'Pellet_host', 'Pellet_phage', 'Pellet_all_established', 'Pellet_host_established', 'Pellet_phage_established'])
stats['Pellet_host_right_fraction'] = stats['Pellet_host_established'] / stats['Pellet_host']
stats['Lysate_host_right_fraction'] = stats['Lysate_host_established'] / stats['Lysate_host']
stats['Pellet_phage_right_fraction'] = stats['Pellet_phage_established'] / stats['Pellet_phage']
stats['Lysate_phage_right_fraction'] = stats['Lysate_phage_established'] / stats['Lysate_phage']
stats.to_csv(f'{outdir}LambdaEvo_barcode_exclusion_stats.csv', index=False)

sequenced_lines = ['Line3', 'Line9', 'Line11', 'Line12', 'Line14', 'Line16']
tmp = stats[stats['Line'].isin(sequenced_lines)]
host_exclude = tmp[tmp['Pellet_host_right_fraction'] < 0.95][['Line', 'Day', 'Pellet_host_right_fraction']].copy().rename(columns={'Pellet_host_right_fraction': 'Right_barcode_fraction'})
phage_exclude = tmp[tmp['Pellet_phage_right_fraction'] < 0.95][['Line', 'Day', 'Pellet_phage_right_fraction']].copy().rename(columns={'Pellet_phage_right_fraction': 'Right_barcode_fraction'})
host_exclude['Type'] = 'Host'
phage_exclude['Type'] = 'Phage'
exclusion_df = pd.concat([host_exclude, phage_exclude], ignore_index=True)
exclusion_df.to_csv(f'{outdir}LambdaEvo_barcode_exclusion_for_WGS.csv', index=False)