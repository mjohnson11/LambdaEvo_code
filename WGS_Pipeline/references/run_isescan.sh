conda activate breseq_env

#pwd ~/WGS_May_Take2_2026/references

isescan.py --seqfile ./LambdaEvo_ancestor_12_07_2026.fasta --output isescan_output

breseq CONVERT-REFERENCE -f GENBANK -s isescan_output/LambdaEvo_ancestor_12_07_2026.fasta.csv -o ./LambdaEvo_ancestor_12_07_2026_IS_annotated.gbk ./LambdaEvo_ancestor_12_07_2026.gbk