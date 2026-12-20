#!/bin/bash

CSV_FILE="../metadata/final_lambdaevo_WGS_metadata.csv"

tail -n +2 "$CSV_FILE" | while IFS=',' read -r Sample_name Files; do
	echo "$Sample_name"
	cp -r "../../../output/breseq_round2/${Sample_name}/output/" "../../../output/breseq_round2_output_copies/${Sample_name}"
done
