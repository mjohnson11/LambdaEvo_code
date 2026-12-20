from DeletionCorrect import correct_bc_errors
import pyarrow
import pandas as pd
import numpy as np
from collections import defaultdict, Counter

metadata = pd.read_csv('../metadata/Final_metadata.csv')

print('Read metadata, reading totals')

bc_totals = Counter()
for j, row in metadata.iterrows():
  td = pd.read_csv(row['File'], sep='\t')
  for bc, count in np.array(td):
    bc_totals[bc] += count
    
print('making an array...')
total_count_map = [[bc, bc_totals[bc]] for bc in bc_totals]
print('Sample:', total_count_map[:3])
print('error correcting...')
corrector = correct_bc_errors(total_count_map, poisson_error_rate=0.15)
print('reading again and correcting while reading...')
# reading twice, but saving some memory
bc_dict = defaultdict(Counter)
for j, row in metadata.iterrows():
  td = pd.read_csv(row['File'], sep='\t')
  for bc, count in np.array(td):
    bc_dict[corrector[bc]][row['Sample']] += count

print('Read files')

samps = list(metadata['Sample'])
mat = []
for bc in bc_dict:
  tmp = bc_dict[bc]
  mat.append([bc]+[tmp[s] for s in samps])

print('Matrix made, nrows:', len(mat))
dat = pd.DataFrame(mat, columns=['Barcode']+samps)
dat['Total_Reads'] = np.sum(dat[samps], axis=1)
dat = dat.sort_values(by='Total_Reads', ascending=False)
dat.to_parquet('../../../output/LambdaEvo_merged_and_corrected.parquet', index=False)