import pandas as pd
import pyarrow
import numpy as np
import warnings
warnings.filterwarnings('ignore', category=pd.errors.PerformanceWarning)
warnings.filterwarnings('ignore', category=RuntimeWarning)
np.seterr(divide='ignore')

cutoff_day = 18

print('loading initial data')
dat = pd.read_parquet('../../../output/LambdaEvo_merged_and_corrected.parquet')
# Some barcodes appear to be primer dimers, as they contain the primer sequences used in the PCR as the barcode, excluding these
dat['BC_is_primer'] = dat['Barcode'].apply(lambda x: 'GAGACCTCGT' in x or 'CGTGGACATC' in x)
dat = dat[(~dat['Barcode'].str.startswith('excluded ')) & (~dat['BC_is_primer'])][[i for i in dat if i != 'BC_is_primer']]

# We detected that one common pair of barcodes are actually on the same duplicated barcode locus in one lineage,
# so we will combine them here:
duplicated_locus_bcs = ['GTAGAAAATGATTCTAATTA', 'TGATTCAATGGAACTCAGGG']
just_dup = dat[dat['Barcode'].isin(duplicated_locus_bcs)]
just_dup['Barcode'] = '_doubleBC_'.join(duplicated_locus_bcs)
just_dup = just_dup.groupby(['Barcode']).mean().round().astype(int).reset_index()
#Remove the two barcodes that are actually on the same locus and replace with the new combined barcode
dat = pd.concat([dat[~dat['Barcode'].isin(duplicated_locus_bcs)], just_dup], axis=0)


print('classifiying barcodes')
host_t0s = ['Pellet-1-T0', 'Pellet-2-T0', 'Pellet-3-T0', 'Pellet-4-T0']
dat['Host_T0_median'] = np.median(dat[host_t0s], axis=1)
dat['Host_T0_sum'] = np.sum(dat[host_t0s], axis=1)
phage_t0s = [ 'Lysate-1-T0','Lysate-2-T0','Lysate-3-T0','Lysate-4-T0']
dat['Phage_T0_median'] = np.median(dat[phage_t0s], axis=1)
dat['Phage_T0_sum'] = np.sum(dat[phage_t0s], axis=1)
dat['Host_barcode'] = ((dat['Host_T0_median']>=5) & (dat['Phage_T0_sum']/dat['Host_T0_median'] < 0.1))

dat['Phage_ATG_evidence'] = dat['Barcode'].str[7:10]=='ATG'
dat['Phage_strong_count_evidence'] = (dat['Phage_T0_median']>=5) & (dat['Host_T0_sum']/dat['Phage_T0_median'] < 0.1)
dat['Reads_in_lysate'] = np.sum(dat[[i for i in dat if i.startswith('Lysate-Line')]], axis=1)
dat['Reads_in_pellet'] = np.sum(dat[[i for i in dat if i.startswith('Pellet-Line')]], axis=1)

dat['Common_in_lysate'] = dat['Reads_in_lysate']>=10
dat['Phage_barcode'] = (dat['Phage_strong_count_evidence'] | ((~dat['Host_barcode']) & dat['Common_in_lysate'] & dat['Phage_ATG_evidence']))

dat['Barcode_type'] = 'Unclassified'
dat.loc[dat['Host_barcode'], 'Barcode_type'] = 'Host_barcode'
dat.loc[dat['Phage_barcode'], 'Barcode_type'] = 'Phage_barcode'

print('None called as phage or host barcodes (good!):', len(dat[(dat['Host_barcode']) & (dat['Phage_barcode'])]))

phage_base = dat[dat['Phage_strong_count_evidence']]
host_base = dat[dat['Host_barcode']]
phage_likely_base = dat[(dat['Barcode_type']!='Host_barcode') & (~dat['Phage_strong_count_evidence']) & (dat['Common_in_lysate'])]
unclass_base = dat[dat['Barcode_type']=='Unclassified']

print(f'Phage barcodes with ATG evidence: {100*len(phage_base[phage_base['Phage_ATG_evidence']])/len(phage_base):.2f}%, out of {len(phage_base)} barcodes')
print(f'Host barcodes with ATG evidence: {100*len(host_base[host_base['Phage_ATG_evidence']])/len(host_base):.2f}%, out of {len(host_base)} barcodes')
print(f'Other "Likely phage" barcodes (with >=10 reads in lysate samples) with ATG evidence: {100*len(phage_likely_base[phage_likely_base['Phage_ATG_evidence']])/len(phage_likely_base):.2f}%, out of {len(phage_likely_base)} barcodes')
print(f'Unclassified barcodes with ATG evidence: {100*len(unclass_base[unclass_base['Phage_ATG_evidence']])/len(unclass_base):.2f}%, out of {len(unclass_base)} barcodes')
print('Null expectation of ATG evidence: {:.2f}%'.format(100*(0.25**3)))
print(f'Unclassified reads in lysate: {unclass_base['Reads_in_lysate'].sum()} ({100*unclass_base['Reads_in_lysate'].sum()/dat['Reads_in_lysate'].sum():0.2f}%), and pellet data: {unclass_base['Reads_in_pellet'].sum()} ({100*unclass_base['Reads_in_pellet'].sum()/dat['Reads_in_pellet'].sum():0.2f}%)')

print('Calls breakdown:\n', dat['Barcode_type'].value_counts())

def call_line_dominance(row):
    if row['Barcode_type']=='Phage_barcode':
        top_count = row['line_lysate_max']
        # looking for match to top count. Ties will not pass the test below so don't matter
        top_pool = [l for l in lines if row[f'{l}_lysate_reads']==top_count][0]
        if top_count/row['Reads_in_lysate'] > 0.95:
            return top_pool
    return 'NotCalled'

# Now going to call phage barcodes that are dominant in any one Line
lines = sorted(set([i.split('-')[1] for i in dat if i.startswith('Lysate-Line')]))
tmp = dat[dat['Reads_in_lysate']>=5000].copy()
for line in lines:
    samps = [i for i in dat if i.startswith(f'Lysate-{line}-')]
    tmp[line+'_lysate_reads'] = np.sum(tmp[samps], axis=1)
tmp['line_lysate_max'] = np.max(tmp[[line+'_lysate_reads' for line in lines]], axis=1)
filt_calls = dict()
for j, row in tmp.iterrows():
    filt_calls[row['Barcode']] = call_line_dominance(row)
    
dat['Dominant_in_lysate_line'] = dat['Barcode'].map(filt_calls).fillna('NotCalled')
dat['Dominant_in_lysate_line'].value_counts()

icols = ['Barcode', 'Barcode_type', 'Phage_ATG_evidence', 'Total_Reads', 'Host_T0_median', 'Host_T0_sum', 'Phage_T0_median', 'Phage_T0_sum', 'Reads_in_lysate', 'Dominant_in_lysate_line']
dat[icols].to_parquet('../../../output/LambdaEvo_barcode_classification.parquet', index=False)

short_icols = ['Barcode', 'Barcode_type', 'Dominant_in_lysate_line']
evo_cols = [i for i in dat if i.startswith('Pellet-') or i.startswith('Lysate-')]

dat = dat[np.sum(dat[evo_cols], axis=1)>0][short_icols + evo_cols]

####

# Excluding barcode counts Day 18 onward based on whether they are established
# in the pellet data where we have DNA / library prep x-contam issues

####

print('Calling established barcodes')
stats = pd.read_csv('../../../output/LambdaEvo_sample_stats_and_exclusion.csv')
exclude_list = list(stats[stats['Exclude']]['Sample'])
exclude_on_reads = list(stats[stats['Exclusion_reason']=='low reads']['Sample'])

# Load data
full_icols = ['Barcode', 'Barcode_type', 'Dominant_in_lysate_line']
icols = ['Barcode', 'Barcode_type']
samps = [i for i in dat if i not in full_icols]
dat['Total_Reads'] = np.sum(dat[samps], axis=1)

# host and phage only dfs
host_only = dat[dat['Barcode_type']=='Host_barcode'].copy()
phage_only = dat[dat['Barcode_type']=='Phage_barcode'].copy()

print('calc-ing freqs')
# initial frequency calculation
for df in [dat, host_only, phage_only]:
  for s in samps:
    df[s+'_freq'] = df[s]/np.sum(df[s])
    

    
print('determining established barcodes')
# determining barcodes established after day 14
lines = set([i.split('-')[1] for i in samps if i.startswith('Pellet') and '-T0' not in i and 'Mixed' not in i])
lines = sorted(lines, key=lambda l: int(l.split('Line')[-1]))
for line in lines:
  week2_pellet = [f'Pellet-{line}-Day{i}' for i in range(7,15)]
  week2_lysate = [f'Lysate-{line}-Day{i}' for i in range(7,15)]
  week2_pellet = [i for i in week2_pellet if i in samps and i not in exclude_on_reads]
  week2_lysate = [i for i in week2_lysate if i in samps and i not in exclude_on_reads]
  dat[f'{line}_week2_pellet_median_freq'] = np.median(dat[[i+'_freq' for i in week2_pellet]], axis=1)
  dat[f'{line}_week2_lysate_median_freq'] = np.median(dat[[i+'_freq' for i in week2_lysate]], axis=1)
  dat[f'{line}_established'] = (((dat[f'{line}_week2_pellet_median_freq']>=0.0001) & (dat['Barcode_type']=='Host_barcode')) | 
                               ((dat[f'{line}_week2_lysate_median_freq']>=0.0001) & (dat['Barcode_type']=='Phage_barcode')))
      
host_only = host_only.merge(dat[['Barcode']+[i for i in dat if i.endswith('_established')]])
phage_only = phage_only.merge(dat[['Barcode']+[i for i in dat if i.endswith('_established')]])

## Exporting raw datasets with established calls
dat[full_icols+[f'{line}_established' for line in lines]+samps].to_parquet('../../../output/LambdaEvo_classified_barcodes.parquet', index=False)
host_only[full_icols+[f'{line}_established' for line in lines]+samps].to_parquet('../../../output/LambdaEvo_classified_barcodes_host_only.parquet', index=False)
phage_only[full_icols+[f'{line}_established' for line in lines]+samps].to_parquet('../../../output/LambdaEvo_classified_barcodes_phage_only.parquet', index=False)

print('recalc-ing freqs')
# calculating corrected frequencies from day 18 on
for df in [dat, host_only, phage_only]:
  for s in samps:
    if s.split('-')[1] in lines:
      if int(s.split('Day')[-1])>=cutoff_day:
        line = s.split('-')[1]
        established_mask = df[f'{line}_established']
        df[s] = np.where(established_mask, df[s], 0) # set counts to zero for non established barcodes day 18 on
        df[s+'_freq'] = df[s]/df[s].sum()

final_samps = [i for i in samps if i not in exclude_list]

dat[full_icols+[f'{line}_established' for line in lines]+final_samps].to_parquet('../../../output/LambdaEvo_classified_barcodes_after_exclusion.parquet', index=False)
host_only[full_icols+[f'{line}_established' for line in lines]+final_samps].to_parquet('../../../output/LambdaEvo_classified_barcodes_after_exclusion_host_only.parquet', index=False)
phage_only[full_icols+[f'{line}_established' for line in lines]+final_samps].to_parquet('../../../output/LambdaEvo_classified_barcodes_after_exclusion_phage_only.parquet', index=False)

## making tidy dfs for plotting visible frequencies
print('Making tidy dfs for plotting visible frequencies')

freq_cols = [i+'_freq' for i in final_samps]
names = ['all_barcodes', 'host_barcodes', 'phage_barcodes']
ic = 0
for df in [dat, host_only, phage_only]:
  tmp = df[np.max(df[[c for c in freq_cols]], axis=1)>=0.001]
  freqs = tmp[full_icols+[s+'_freq' for s in final_samps]].melt(id_vars=full_icols, var_name='Sample', value_name='Frequency')
  counts = tmp[full_icols+final_samps].melt(id_vars=full_icols, var_name='Sample', value_name='Count')

  print('df melted')

  freqs = freqs[freqs['Frequency']>=0.001][full_icols+['Sample', 'Frequency']]
  freqs['Sample'] = freqs['Sample'].str.split('_freq').str[0]

  print('writing files')

  big_tidy = freqs.merge(counts, on=full_icols+['Sample'])
  big_tidy.to_parquet(f'../../../output/LambdaEvo_tidy_visible_{names[ic]}_after_exclusion.parquet', index=False)
  ic += 1