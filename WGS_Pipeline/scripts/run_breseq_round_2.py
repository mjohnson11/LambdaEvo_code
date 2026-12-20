import subprocess
import pandas as pd
import os
from sys import argv

start = int(argv[1])
end = int(argv[2])

if not os.path.exists('../../../output/breseq_round2/'):
    os.makedirs('../../../output/breseq_round2/')

sample_df = pd.read_csv('../metadata/final_lambdaevo_WGS_metadata.csv')
sample_df = sample_df[(~sample_df['Sample_name'].str.contains('Time0')) & (sample_df['Sample_type']=='Pellet')].sort_values(by='Sample_name')
print(len(sample_df), 'rows')
for j, row in sample_df.iloc[start:end].iterrows():
    samp = row['Sample_name']
    files = [f'../../../reads/{f}' for f in row['Files'].split(' ')]
    line = samp.split('-')[1]
    print(samp, line, files)
    if not os.path.exists(f'../../../output/breseq_round2/{samp}/'):
        os.makedirs(f'../../../output/breseq_round2/{samp}/')
    command = f'nice -n 19 nohup conda run -n breseq_env breseq -p --polymorphism-frequency-cutoff 0 -o ../../../output/breseq_round2/{samp}/ -n {samp}_breseq_round2 -r ../metadata/LambdaEvo_ancestor_12_07_2026_IS_annotated.gbk --user-evidence-gd ../../../output/breseq_round1/{line}_merged_finalfilter.gd {" ".join(files)} > "../../../logs/{samp}_breseq_round2" 2>&1 < /dev/null &'
    subprocess.run(command, shell=True, executable='/bin/bash', check=True)
