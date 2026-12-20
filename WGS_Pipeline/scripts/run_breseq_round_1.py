import subprocess
import pandas as pd
import os
from sys import argv

start = int(argv[1])
end = int(argv[2])

if not os.path.exists('../../../output/breseq_round1/'):
    os.makedirs('../../../output/breseq_round1/')

sample_df = pd.read_csv('../metadata/final_lambdaevo_WGS_metadata.csv')
for j, row in sample_df.iloc[start:end].iterrows():
    samp = row['Sample_name']
    files = [f'../../../reads/{f}' for f in row['Files'].split(' ')]
    print(samp, files)
    if not os.path.exists(f'../../../output/breseq_round1/{samp}/'):
        os.makedirs(f'../../../output/breseq_round1/{samp}/')
    
    command = f'nice -n 19 nohup conda run -n breseq_env breseq -p -o ../../../output/breseq_round1/{samp}/ -n {samp}_breseq_round1 -r ../metadata/LambdaEvo_ancestor_12_07_2026_IS_annotated.gbk {" ".join(files)} > "../../../logs/{samp}_breseq_round1" 2>&1 < /dev/null &'
    if row['Sample_type'] == 'Lysate-nanopore-lowdepth':
        command = command.replace('breseq -p', 'breseq -p -x') # nanopore settings
    subprocess.run(command, shell=True, executable='/bin/bash', check=True)
