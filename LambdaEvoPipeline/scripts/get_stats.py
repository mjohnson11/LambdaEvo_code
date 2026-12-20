from sys import argv
import pandas as pd

flist = list(pd.read_csv('../metadata/Final_metadata.csv')['File'].apply(lambda f: f[:f.index('.codes')]+'.log'))

#print(flist)
mat = []
for f in flist:
    with open(f, 'r') as infile:
        for line in infile:
            if line.startswith('Reads'):
                s = line.split()
                reads = int(s[1])
                multiplexed = int(s[3])
                usable = int(s[5])
                unique = int(s[9])
    mat.append([f, reads, multiplexed, usable, unique]) 

td = pd.DataFrame(mat, columns=['File', 'reads', 'multiplexed', 'usable', 'unique'])
td['inlineFailPerc'] = (td['reads']-td['multiplexed'])/td['reads']
td['regexFailPerc'] = (td['multiplexed']-td['usable'])/td['multiplexed']
td.to_csv('../../../output/lane_stats/all_sample_stats.csv', index=False)
