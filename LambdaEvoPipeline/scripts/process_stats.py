import pandas as pd
import pyarrow
from glob import glob

# excluded due to apparent extraction / library prep x-contam
exclusion_list = [
    'Pellet-Line1-Day22',
    'Pellet-Line6-Day20',
    'Pellet-Line7-Day20',
    'Pellet-Line7-Day23',    
    'Pellet-Line8-Day20',
    'Pellet-Line8-Day21',
    'Pellet-Line8-Day23',    
    'Pellet-Line9-Day21',
    'Pellet-Line9-Day23',
    'Pellet-Line10-Day21',
    'Pellet-Line10-Day23',
    'Pellet-Line11-Day20',
    'Pellet-Line11-Day21',
    'Pellet-Line12-Day20',
    'Pellet-Line12-Day24',
    'Pellet-Line14-Day21',
    'Pellet-Line14-Day23',
    'Pellet-Line15-Day21',
    'Pellet-Line16-Day21',
    'Pellet-Line17-Day23',
    'Pellet-ControlLine18-Day22',
    'Pellet-ControlLine18-Day24',
    'Pellet-ControlLine18-Day26',
    'Pellet-ControlLine18-Day28',
    'Pellet-ControlLine19-Day23',
    'Pellet-ControlLine19-Day26',
    'Pellet-ControlLine19-Day28',
    'Pellet-ControlLine20-Day20',
    'Pellet-ControlLine20-Day23',
    'Pellet-ControlLine20-Day24',
    'Pellet-ControlLine20-Day26',
    'Pellet-ControlLine20-Day28',
]


def exclusion(row):
    if row['reads'] < 100000 or row['Sample'] in exclusion_list:
        return True
    else:
        return False
    
def exclusion_reason(row):
    if row['reads'] < 100000:
        return 'low reads'
    elif row['Sample'] in exclusion_list:
        return 'apparent gDNA cross-contamination'
    else:
        return ''

metadata = pd.read_csv('../metadata/Final_metadata.csv')
metadata['File'] = metadata['File'].apply(lambda f: f[:f.index('.codes')])
stats = pd.read_csv('../../../output/lane_stats/all_sample_stats.csv')
stats['File'] = stats['File'].apply(lambda f: f[:f.index('.log')])
meta_stats = metadata.merge(stats, on='File', how='outer')

meta_stats['Exclude'] = meta_stats.apply(exclusion, axis=1)
meta_stats['Exclusion_reason'] = meta_stats.apply(exclusion_reason, axis=1)

# Get error correction data from big dataframe
dat = pd.read_parquet('../../../output/LambdaEvo_merged_and_corrected.parquet')
exer = dat[dat['Barcode']=='excluded error'].melt(id_vars=['Barcode'], var_name='Sample', value_name='excluded error')[['Sample', 'excluded error']]
exlow = dat[dat['Barcode']=='excluded low count'].melt(id_vars=['Barcode'], var_name='Sample', value_name='excluded low count')[['Sample', 'excluded low count']]
meta_stats = meta_stats.merge(exer, on='Sample', how='inner')
meta_stats = meta_stats.merge(exlow, on='Sample', how='inner')
meta_stats['ErrorCorrectionExcluded'] = (meta_stats['excluded error']+meta_stats['excluded low count']) / meta_stats['usable']
meta_stats.to_csv('../../../output/LambdaEvo_sample_stats_and_exclusion.csv', index=False)