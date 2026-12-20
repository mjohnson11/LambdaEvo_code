import pandas as pd
from isal import igzip
import ahocorasick_rs
from collections import Counter
import time
from sys import argv


start = int(argv[1])
end = int(argv[2])

def FourLineFastq(handle, decode=False):
    """
    Reads 4 lines from the file and returns 1, 2, and 4 with newlines stripped
    The only check for fastq format is that line 3 starts with '+'
    """
    # line reading function depends on decode flag
    parse_line = (lambda h: h.readline().decode()) if decode else (lambda h: h.readline())
        
    while True:
        line = parse_line(handle)     
        if not line:
            # end of file
            break       
        title = line.rstrip()
        seq = parse_line(handle).rstrip()
        jnk_line = parse_line(handle)
        if jnk_line[0] != "+":
            print(title, seq, jnk_line)
            raise ValueError("Looks like this isn’t a strictly 4-line fastq file")
        qual = parse_line(handle).rstrip()
        yield (title, seq, qual)

def reverse_complement(seq: str) -> str:
    complement = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A', 'N': 'N'}
    return ''.join(complement[base] for base in reversed(seq))


meta = pd.read_csv('../metadata/final_lambdaevo_WGS_metadata.csv')

# kmers for checking rough coverage, off-target barcode loci issues, and one important deletion mutation
kmers = {
    'plasmid': [
        'tttccgctcgccgaactgaa',
        'catgcatccaccatcgcaga'
    ],
    'lambda': [
        'AACACTGGCAGATTACGCCC',
        'AGACGATCTGGTACGCAATA',
        'CGCAATGGCCATTAACCGCG',
        'TTGTGGTGGGTAACCGTCGT',
        'CCGTAATAGCGATGCGTAAT'
    ],
    'phage_bc_homology_arms': [
        'CGATGCGTAATGTGTGTATT',
        'GGTGATGGCTTCCCTGGGGT'
    ],
    'deleted_during_barcoding': [
        'TTGCCGTCGTTGTCGGGCGG',
        'TGAAAGGGATTAACGTGAAG'
    ],
    'double_barcode': [
        'CCTCGTGGACCTGCAGCGTA'
    ],
    'pre_barcode': [
        'TGCGATGTCCACGAGGTCTC',
        'TGCGATGTCCACGAGGTCTC'
    ],
    'post_barcode': [
        'GTACGCTGCAGGTCGACGGG',
        'GTACGCTGCAGGTCGACGGG'
    ],
    'tn7_bc_flanks': [
        'ttagccgacgtgggccgctc',
        'tggggatcttgaagtaccta'
    ],
    'outside_tn7': [
        'gcaggatgtttgattaaaaa',
        'caacgtcggtgcctttgatc'
    ],
    'NEB10-beta': [
        'GCGCTGGCCATTTACGGCGC',
        'TGTGCAGTGCTGAATGCGGA',
        'CGTCCCGCTGATTGCCTCCG',
        'GATGATTCATTCTATTTTAG',
        'AACTGACGCTTCGGATCCCA'
    ],
    'LbCpf1': [
        'gcggcggtcatcttcatact',
        'gtctttagaaatggttgaaa',
        'ttgtatagccttcgccataa',
        'tctttacgcagattaatttc',
        'cctaccggaatggccttaaa'
    ],
    'tn7_insertion_site': [
        'agaaaaatgccccgcttacg'
    ],
    'lamB_18bp_deletion': [
        'ctcgcagggttctggcgttg'
    ]
}

# Adding kmers for misalignment / recombination work
useful_kmers_df = pd.read_csv("../metadata/useful_kmers_summary.csv")
for i, row in useful_kmers_df.iterrows():
    name = f'{row['scaffold']}_potential_recomb'
    if name not in kmers:
        kmers[name] = []
    kmers[name].append(row['kmer'])

kmers = {k: [s.upper() for s in v] for k, v in kmers.items()}
paired_kmers = {kmers[x][0]: (kmers[x][1], x) for x in ['phage_bc_homology_arms', 'tn7_bc_flanks', 'outside_tn7', 'pre_barcode', 'post_barcode']}
rc_paired_kmers = {reverse_complement(v[0]): (reverse_complement(k), v[1]) for k, v in paired_kmers.items()}

all_kmers = {s for v in kmers.values() for s in v}
rc_kmers = {s: reverse_complement(s) for s in all_kmers}
rc_kmers.update({v: k for k, v in rc_kmers.items()})

kmer_list = list(set(rc_kmers.keys()))
automaton = ahocorasick_rs.AhoCorasick(kmer_list)

for j, row in meta.iloc[start:end].iterrows():
    print(row['Sample_name'], row['Files'])
    otime = time.time()
    f = row['Files'].split(' ')[0]
    kmer_d = {k: 0 for k in all_kmers}
    paired_kmer_d = {k: Counter() for k in paired_kmers}
    with igzip.open(f'../../../reads/{f}', 'rt') as handle:
        rc = 0
        for title, seq, qual in FourLineFastq(handle):
            # find_matches_as_indexes returns matching (pattern_idx, start, end)
            for kmer_idx, start, end in automaton.find_matches_as_indexes(seq, overlapping=True):
                kmer = kmer_list[kmer_idx]
                # --- Forward Orientation ---
                if kmer in kmer_d:
                    kmer_d[kmer] += 1
                    if kmer in paired_kmers and start <= 30:
                        paired_kmer, kmer_type = paired_kmers[kmer]
                        extra_seq = seq[end:]
                        if paired_kmer in extra_seq:
                            dist_between = extra_seq.rfind(paired_kmer)
                            paired_kmer_d[kmer][dist_between] += 1

                # --- Reverse Complement Orientation ---
                else:
                    rck = rc_kmers[kmer]
                    kmer_d[rck] += 1
                    if kmer in rc_paired_kmers and start <= 30:
                        paired_kmer, kmer_type = rc_paired_kmers[kmer]
                        extra_seq = seq[end:]
                        if paired_kmer in extra_seq:
                            dist_between = extra_seq.rfind(paired_kmer)
                            paired_kmer_d[rc_kmers[paired_kmer]][dist_between] += 1
            rc += 1
    print(f"Time taken for {row['Sample_name']}, {rc} reads: {time.time() - otime:.2f} seconds")

    mat = []
    pair_mat = []
    for n in kmers:
        for k in kmers[n]:
            mat.append([n, k, kmer_d[k]])
            if k in paired_kmers:
                for dist in paired_kmer_d[k]:
                    pair_mat.append([n, k, dist, paired_kmer_d[k][dist]])

    mat.append(['Total Reads', 'NA', rc])

    kmer_df = pd.DataFrame(mat, columns=['kmer_type', 'kmer', 'count'])
    pair_kmer_df = pd.DataFrame(pair_mat, columns=['kmer_type', 'kmer', 'distance', 'count'])
    kmer_df.to_csv(f'../../../output/kmer_data/{row["Sample_name"]}_kmer_counts.csv', index=False)
    pair_kmer_df.to_csv(f'../../../output/kmer_data/{row["Sample_name"]}_paired_kmer_counts.csv', index=False)
