import subprocess
import pandas as pd


barcodes = {
    'Lambda_manual': (19003, 19023),
    'NZ_CP053604_Tn7BC': (3999193, 3999213)
}

sample_df = pd.read_csv('../metadata/final_lambdaevo_WGS_metadata.csv')
sample_df = sample_df[(~sample_df['Sample_name'].str.contains('Time0')) & (sample_df['Sample_type']=='Pellet')].sort_values(by='Sample_name')
lines = sorted(set([i.split('-')[1] for i in sample_df['Sample_name']]))
for line in lines:
    samples = sorted([i for i in sample_df['Sample_name'] if i.split('-')[1] == line])
    print(line, samples)
    files = [f'../../../output/breseq_round1/{s}/output/output.gd' for s in samples]
    subprocess.run(['gdtools', 'merge', '-o', f'../../../output/breseq_round1/{line}_merged.gd', '-e'] + files)

    infile = f'../../../output/breseq_round1/{line}_merged.gd'
    outfile = f'../../../output/breseq_round1/{line}_merged_finalfilter.gd'
    with open(infile) as f:
        with open(outfile, 'w') as out:
            for gd_line in f:
                # Because SUB and DEL mutations can overlap SNPs, including them would cause an error in the next round
                if gd_line.startswith('SUB') or gd_line.startswith('DEL'):
                    continue
                if gd_line.startswith('SNP') or gd_line.startswith('RA'):
                    parts = gd_line.strip().split('\t')
                    seq_id = parts[3]
                    pos = int(parts[4])
                    in_bc = False
                    for barcode, (start, end) in barcodes.items():
                        if seq_id == barcode and start <= pos <= end:
                            in_bc = True
                    if not in_bc:
                        out.write(gd_line)
                else:
                    out.write(gd_line)