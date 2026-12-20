import genomediff as gd
import pandas as pd
import numpy as np
from glob import glob
from collections import defaultdict
import os

outdir = '../../../output/'

def make_mut_id(rec, gd_data):
    if rec.type == 'MOB':
        return f"{rec.attributes['repeat_name']}_strand{rec.attributes['strand']}_dup{rec.attributes['duplication_size']}"
    elif rec.type =='INS':
        if 'insert_position' not in rec.attributes:
            ins_pos = 'NA'
        else:
            ins_pos = str(rec.attributes['insert_position'])
        return ins_pos+'_'+str(rec.attributes['new_seq'])
    elif rec.type in ['SNP', 'SUB']:
        return str(rec.attributes['ref_seq'])+'_'+str(rec.attributes['new_seq'])
    elif rec.type == 'DEL':
        return '_size'+str(rec.attributes['size'])
    else:
        return ''


def get_coverage(rec, gd_data, cov_col):
    evs = [i for i in gd_data.evidence if i.id in rec.parent_ids and i.type=='RA']
    if len(evs) == 0:
        return 'NA'
    return ';'.join([str(i.attributes[cov_col]) for i in evs])


def get_evidence_attribute(rec, gd_data, attr):
    evs = [i for i in gd_data.evidence if i.id in rec.parent_ids]
    if len(evs) == 0:
        return 'NA'
    return ';'.join([str(i.attributes[attr]) for i in evs if attr in i.attributes])


def get_freq(rec, gd_data):
    # For SNPs, use the polymorphism frequency
    if rec.type == 'SNP':
        evs = [i for i in gd_data.evidence if i.id in rec.parent_ids]
        assert len(evs) == 1
        return evs[0].attributes['polymorphism_frequency']
    else:
        return rec.attributes['frequency'] if 'frequency' in rec.attributes else np.nan
    

def process_ev_pid(pid, gd_data):
    ev = [i for i in gd_data.evidence if i.id == pid][0]
    return ev.type+'_'+str(pid)


def process_evidence(rec, gd_data):
    pids = rec.parent_ids
    # Weird thing here where for the urls, for mutations with a single RA
    # evidence, the url is the id, not the parent id
    if len(pids) == 1:
        ev = [i for i in gd_data.evidence if i.id == pids[0]][0]
        if ev.type == 'RA':
            return 'RA_'+str(rec.id)
        else:
            return ev.type+'_'+str(pids[0])
    else:
        return ';'.join([process_ev_pid(pid, gd_data) for pid in pids])


def process_mutations(file, extra_cols=[]):
    gd_data = gd.GenomeDiff.read(open(file, 'r', encoding='utf-8'))
    mat = []
    for rec in gd_data.mutations:
        tmp = [rec.type, rec.seq_id, rec.position, f'{rec.seq_id}_{rec.position}_{rec.type}_{make_mut_id(rec, gd_data)}', rec.id]
        tmp += [';'.join([str(pid) for pid in rec.parent_ids]), process_evidence(rec, gd_data)] 
        tmp += [rec.attributes[c] if c in rec.attributes else '' for c in extra_cols]
        new_cov = get_coverage(rec, gd_data, 'new_cov')
        total_cov = get_coverage(rec, gd_data, 'total_cov')
        reject = get_evidence_attribute(rec, gd_data, 'reject')
        use_freq = get_freq(rec, gd_data)
        # coverage threshold for reporting frequency for mutations with RA evidence
        # if they have less than 3 reads on one strand supporting the mutation, the frequency is not reliable, so report it as NA and not include it in timecourses
        # for mutations with multiple RA evidence, I will take the minimum coverage across strands for each RA evidence, then take the maximum of those
        if total_cov != 'NA':
            max_min_total_cov = np.max([np.min([int(j) for j in i.split('/')]) for i in total_cov.split(';')])
            if max_min_total_cov < 3:
                freq = np.nan
            else:
                freq = use_freq
        else:
            freq = use_freq
        tmp += [freq, new_cov, total_cov, reject]
        mat.append(tmp)

    df = pd.DataFrame(mat, columns=['type', 'seq_id', 'position', 'mutId', 'id', 'parent_ids', 'pids_for_url'] + extra_cols + ['frequency', 'new_cov', 'total_cov', 'reject'])
    if df['mutId'].duplicated().any():
        # If breseq emitted redundant user-defined MOB records with the same (seq_id, position, repeat_name, strand, duplication_size)
        # mapped to different reference IS copies in the same sample, keep the record with the highest frequency.
        df = df.sort_values('frequency', ascending=False, na_position='last').drop_duplicates(subset=['mutId'], keep='first').sort_index().reset_index(drop=True)
    return df


def screen_by_t0(df):
    t0_freqs = df[['frequency_Day'+tp for tp in time_zero_samps]]
    t0_freqs = t0_freqs.fillna(0)
    return df[t0_freqs.max(axis=1) < 0.95]


def screen_out_rejections(df):
    tps = [i.split('frequency_Day')[-1] for i in df.columns if i.split('_')[0]=='frequency' and i.split('frequency_Day')[-1] not in time_zero_samps]
    reject_cols = ['reject_Day'+tp for tp in tps]
    reject_cols = [c for c in reject_cols if c in df.columns]
    if len(reject_cols) == 0:
        return df
    reject_df = df[reject_cols].fillna('')
    return df[reject_df.apply(lambda row: len([i for i in reject_cols if 'HOMOPOLYMER' not in row[i]])==len(reject_cols), axis=1)]


def screen_row_by_cov(row, tps, freq_thresh, cov_thresh):
    for tp in tps:
        if row['frequency_Day'+tp] >= freq_thresh:
            if row['new_cov_Day'+tp] == 'NA':
                return True # not filtering by coverage for things without RA evidence
            else:
                # take the minimum coverage across strands for each RA evidence, then take the maximum of those if there are multiple RA evidence
                max_min_cov = np.max([np.min([int(j) for j in i.split('/')]) for i in row['new_cov_Day'+tp].split(';')])
                if max_min_cov >= cov_thresh:
                    return True

    return False


def fix_unchanging_col(row, col, use_samps):
    vals = set()
    for c in use_samps:
        if pd.notna(row[col+'_Day'+c.split('-Day')[1]]):
            vals.add(row[col+'_Day'+c.split('-Day')[1]])
    if len(vals) > 1:
        print('Warning: multiple values for column {} across timepoints: {}'.format(col, vals), row['mutId'])
    return vals.pop() if len(vals) > 0 else np.nan


def screen_by_coverage(df, freq_thresh=0.1, cov_thresh=3):
    """
    For mutations supported by RA evidence:
    * must have one timepoint frequency above 10% and minimum coverage of 3 reads on each strand
    """
    tps = [i.split('frequency_Day')[-1] for i in df.columns if i.split('_')[0]=='frequency' and i.split('frequency_Day')[-1] not in time_zero_samps]
    return df[df.apply(lambda x: screen_row_by_cov(x, tps, freq_thresh, cov_thresh), axis=1)]


def merge_same_location_mutations(df, val_cols, unchanging_cols):
    """
    Collapse multi-bp RA insertions that breseq decomposes into consecutive 1-bp INS rows
    (insert_position = 1, 2, ..., k) at the same (seq_id, position) with identical frequencies.
    Does not merge MOB, DEL, or distinct INS alleles (e.g., RA vs JC insertions with different frequencies).
    """
    df_other = df[df['type'] != 'INS'].copy()
    df_ins = df[df['type'] == 'INS'].copy()

    if df_ins.empty:
        return df

    freq_cols = [c for c in df.columns if c.startswith('frequency_Day')]
    semicolon_val_bases = ['id', 'parent_ids', 'pids_for_url', 'new_cov', 'total_cov']
    semicolon_merge_cols = [c for c in df.columns
                            if any(c.startswith(vc + '_Day') for vc in semicolon_val_bases)]

    def parse_ins_mut_id(mut_id, seq_id, position):
        suffix = mut_id[len(f'{seq_id}_{position}_INS_'):]
        ins_pos_str, new_seq = suffix.split('_', 1)
        ins_pos = int(ins_pos_str) if ins_pos_str.isdigit() else None
        return ins_pos, new_seq

    result_rows = []
    for (seq_id, position), group in df_ins.groupby(['seq_id', 'position'], sort=False):
        if len(group) == 1:
            result_rows.append(group.iloc[0].to_dict())
            continue

        # Group INS rows at this position by their frequency vector across timepoints
        # and whether they are numbered RA insert_positions (1, 2, ..., k)
        parsed = [parse_ins_mut_id(r['mutId'], seq_id, position) for _, r in group.iterrows()]
        if all(p[0] is not None for p in parsed):
            freq_tuples = {
                tuple(None if pd.isna(r[c]) else round(float(r[c]), 4) for c in freq_cols)
                for _, r in group.iterrows()
            }
            if len(freq_tuples) == 1:
                # Sort by insert_position (1, 2, ..., k) and concatenate the inserted sequence
                order = np.argsort([p[0] for p in parsed])
                sorted_group = group.iloc[order]
                sorted_parsed = [parsed[i] for i in order]
                ins_positions = [p[0] for p in sorted_parsed]
                merged_seq = ''.join(p[1] for p in sorted_parsed)

                row = {c: np.nan for c in df.columns}
                row['seq_id'] = seq_id
                row['position'] = position
                row['type'] = 'INS'
                row['mutId'] = f'{seq_id}_{position}_INS_{ins_positions[0]}-{ins_positions[-1]}_{merged_seq}'

                for col in unchanging_cols:
                    if col not in df.columns:
                        continue
                    vals = [v for v in sorted_group[col] if pd.notna(v)]
                    unique_vals = list(dict.fromkeys(str(v) for v in vals))
                    row[col] = ';'.join(unique_vals) if unique_vals else np.nan

                for col in freq_cols:
                    row[col] = np.nanmean(sorted_group[col])

                for col in semicolon_merge_cols:
                    non_na = [str(v) for v in sorted_group[col] if pd.notna(v)]
                    row[col] = ';'.join(non_na) if non_na else np.nan

                for col in ['in_homologous_segment', 'Fixed_at_some_point']:
                    if col in df.columns:
                        row[col] = sorted_group.iloc[0][col]

                result_rows.append(row)
                continue

        # Otherwise keep distinct INS alleles separate
        for _, r in group.iterrows():
            result_rows.append(r.to_dict())

    df_merged_ins = pd.DataFrame(result_rows, columns=df.columns)
    return pd.concat([df_other, df_merged_ins], ignore_index=True)


def flag_mutations_in_homologous_segments(df, homologous_segs):
    df['in_homologous_segment'] = False
    for idx, row in df.iterrows():
        if row['seq_id'] in homologous_segs:
            for start, end in homologous_segs[row['seq_id']]:
                if start <= row['position'] <= end:
                    df.at[idx, 'in_homologous_segment'] = True
                    break
    return df


time_zero_samps = ['Pellet-HostTime0-1', 'Pellet-HostTime0-2', 'Lysate-LambdaTime0-1']

unchanging_cols = ['mutation_category', 'size', 'gene_name', 'gene_position', 'gene_product', 'gene_strand', 'locus_tag', 'locus_tags_overlapping', 'locus_tags_inactivated',
                    'snp_type', 'aa_position', 'aa_ref_seq', 'aa_new_seq']

exclusion = pd.read_csv(f'{outdir}LambdaEvo_barcode_exclusion_for_WGS.csv')
exclude_dict = defaultdict(list)
for _, row in exclusion.iterrows():
    exclude_dict['Pellet-'+row['Line']+'-Day'+str(row['Day'])].append(row['Type'])

homologous_segs_df = pd.read_csv('../metadata/unique_homologous_segments.csv')
homologous_segs = defaultdict(set)
for _, row in homologous_segs_df.iterrows():
    for i in ['q', 's']:
        homologous_segs[row[f'{i}seqid']].add((min(row[f'{i}start'], row[f'{i}end']), max(row[f'{i}start'], row[f'{i}end'])))

host_seq_ids = ['NZ_CP053604_Tn7BC', 'LbCas12LOM']
lambda_seq_ids = ['Lambda_manual']

barcodes = {
    'Lambda_manual': (19003, 19023),
    'NZ_CP053604_Tn7BC': (3999193, 3999213)
}

flist = glob(f'{outdir}breseq_round2_output_copies/*')
samps = [i.split('/')[-1] for i in flist]

val_cols = ['id', 'parent_ids', 'pids_for_url', 'frequency', 'new_cov', 'total_cov', 'reject']
lines = sorted(set([i.split('-')[1] for i in samps]))
for line in lines:
    use_samps = sorted([i for i in samps if i.split('-')[1] == line], key=lambda x: int(x.split('-Day')[1]))
    print(line, use_samps)
    td = process_mutations(f'{outdir}breseq_round2_output_copies/{use_samps[0]}/evidence/annotated.gd', unchanging_cols)
    assert len(td) == len(td['mutId'].unique())
    if use_samps[0] in exclude_dict:
        if 'Host' in exclude_dict[use_samps[0]]:
            td.loc[td['seq_id'].isin(host_seq_ids), val_cols] = np.nan
        if 'Phage' in exclude_dict[use_samps[0]]:
            td.loc[td['seq_id'].isin(lambda_seq_ids), val_cols] = np.nan
    for samp in use_samps[1:]:
        td2 = process_mutations(f'{outdir}breseq_round2_output_copies/{samp}/evidence/annotated.gd', unchanging_cols)
        assert len(td2) == len(td2['mutId'].unique())
        # Set values to nan for samples that need to be excluded due to gDNA cross-contamination (based on barcode contamination)
        if samp in exclude_dict:
            if 'Host' in exclude_dict[samp]:
                td2.loc[td2['seq_id'].isin(host_seq_ids), val_cols] = np.nan
            if 'Phage' in exclude_dict[samp]:
                td2.loc[td2['seq_id'].isin(lambda_seq_ids), val_cols] = np.nan
        td = td.merge(td2[['type', 'seq_id', 'position', 'mutId']+val_cols+unchanging_cols], on=['type', 'seq_id', 'position', 'mutId'], how='outer', suffixes=('', '_Day'+samp.split('-Day')[1]))
    for samp in time_zero_samps:
        td2 = process_mutations(f'{outdir}breseq_round1_output_copies/{samp}/evidence/annotated.gd', unchanging_cols)
        assert len(td2) == len(td2['mutId'].unique())
        td = td.merge(td2[['type', 'seq_id', 'position', 'mutId']+val_cols+unchanging_cols], on=['type', 'seq_id', 'position', 'mutId'], how='left', suffixes=('', '_Day'+samp))
     
    td = td.rename(columns={i: i+'_Day'+use_samps[0].split('-Day')[1] for i in val_cols+unchanging_cols})
    for c in unchanging_cols:
        td[c] = td.apply(lambda x: fix_unchanging_col(x, c, use_samps), axis=1)
        

    icols = ['type', 'seq_id', 'position', 'mutId']
    td = td[icols+unchanging_cols+sorted([i+'_Day'+j.split('-Day')[1] for i in val_cols for j in use_samps]+[i+'_Day'+j for i in val_cols for j in time_zero_samps], key=lambda x: x[:5])]
    td.to_csv(f'{outdir}processed_mutations/{line}_mutations.tsv', index=False, sep='\t')
    print(f'\t{len(td)} total mutations')
    td = screen_by_t0(td)
    print(f'\t{len(td)} mutations after filtering out those fixed at T0')
    td = screen_out_rejections(td)
    print(f'\t{len(td)} mutations after filtering out those flagged as a HOMOPOLYMER rejection on any day')
    # filtering out barcode mutations
    for seq_id, (start, end) in barcodes.items():
        td = td[~((td['seq_id'] == seq_id) & (td['position'] >= start-5) & (td['position'] <= end+5))]
    td = screen_by_coverage(td)
    print(f'\t{len(td)} mutations after filtering by coverage')
    td = flag_mutations_in_homologous_segments(td, homologous_segs)
    tps = [i.split('frequency_Day')[-1] for i in td.columns if i.split('_')[0]=='frequency' and i.split('frequency_Day')[-1] not in time_zero_samps]
    td['Fixed_at_some_point'] = td.apply(lambda x: screen_row_by_cov(x, tps, 0.95, 3), axis=1)
    print(f'\t{len(td[td["in_homologous_segment"]])} mutations in homologous segments')
    filt = td[(~td['in_homologous_segment'])]
    filt.to_csv(f'{outdir}processed_mutations/{line}_mutations_filtered.tsv', index=False, sep='\t')
    print(f'\t{len(filt)} mutations after filtering out those fixed in homologous segments')
    td[td['in_homologous_segment']].to_csv(f'{outdir}processed_mutations/{line}_mutations_in_homologous_segments.tsv', index=False, sep='\t')
    filt = merge_same_location_mutations(filt, val_cols, unchanging_cols)
    print(f'\t{len(filt)} mutations after merging same-location insertions, deletions, and mobile elements')
    filt.to_csv(f'{outdir}processed_mutations/{line}_mutations_filtered_merged.tsv', index=False, sep='\t')