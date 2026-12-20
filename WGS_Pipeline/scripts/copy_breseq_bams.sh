#!/bin/bash

CSV_FILE="../metadata/final_lambdaevo_WGS_metadata.csv"

tail -n +2 "$CSV_FILE" | while IFS=',' read -r Sample_name Files; do
	echo "$Sample_name"
	cp "../../../output/breseq_round1/${Sample_name}/data/reference.bam" "../../../output/breseq_round1_bams/${Sample_name}.bam"
        cp "../../../output/breseq_round1/${Sample_name}/data/reference.bam.bai" "../../../output/breseq_round1_bams/${Sample_name}.bam.bai"
done
