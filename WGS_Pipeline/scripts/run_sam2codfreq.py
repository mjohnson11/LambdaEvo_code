#!/usr/bin/env python3
"""Run Stanford HIVDB `sam2codfreq` across all 17 Day-30 (Day-27 for Line 9) Nanopore BAMs.

Run inside the codfreq_env conda environment:
    conda run -n codfreq_env python3 code/WGS_Pipeline/scripts/run_sam2codfreq.py
"""

import csv
import os
import subprocess
from Bio import SeqIO
from Bio.Seq import Seq
from codfreq.sam2codfreq import sam2codfreq

GBK = "code/WGS_Pipeline/metadata/LambdaEvo_ancestor_12_07_2026_IS_annotated.gbk"
BAM_DIR = "output/breseq_round1_bams"
OUT_DIR = "output/sam2codfreq"


def main():
    os.makedirs(OUT_DIR, exist_ok=True)

    # 1. Build Lambda_manual profile (+ strand CDSs; sam2codfreq uses 1-based inclusive refRanges)
    rec = next(r for r in SeqIO.parse(GBK, "genbank") if r.name == "Lambda_manual")
    ref = {"fragmentName": "Lambda_manual", "refSequence": str(rec.seq).upper()}
    fragments = []
    for feat in rec.features:
        if feat.type == "CDS" and feat.location.strand == 1:
            start1, end1 = int(feat.location.start) + 1, int(feat.location.end)
            if (end1 - start1 + 1) % 3 == 0:
                gene = feat.qualifiers.get("gene", ["?"])[0].split()[0]
                fragments.append({
                    "fragmentName": gene,
                    "fromFragment": "Lambda_manual",
                    "geneName": gene,
                    "refRanges": [[start1, end1]],
                })

    # 2. Extract Lambda_manual reads and run sam2codfreq for each of the 17 lines
    for line in range(1, 18):
        day = 27 if line == 9 else 30
        bam = f"{BAM_DIR}/Lysate-Line{line}-Day{day}_nanopore.bam"
        tmp_bam = f"{OUT_DIR}/_tmp_Line{line}_lambda.bam"
        out_tsv = f"{OUT_DIR}/Line{line}.codfreq"

        subprocess.run(["samtools", "view", "-b", "-o", tmp_bam, bam, "Lambda_manual"], check=True)
        subprocess.run(["samtools", "index", tmp_bam], check=True)

        codonstat, _ = sam2codfreq(tmp_bam, ref, fragments, workers=4, site_quality_cutoff=15, log_format="text")

        with open(out_tsv, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(["gene", "position", "total", "codon", "count", "aa", "frequency"])
            for (gene, pos), counts in sorted(codonstat.items()):
                tot = sum(counts.values())
                for codon_raw, cnt in counts.most_common():
                    codon = codon_raw.decode() if isinstance(codon_raw, bytes) else str(codon_raw)
                    aa = str(Seq(codon).translate(table=11)) if len(codon) == 3 and set(codon) <= set("ACGT") else "?"
                    w.writerow([gene, pos, tot, codon, cnt, aa, f"{cnt / tot:.4f}"])

        os.remove(tmp_bam)
        os.remove(tmp_bam + ".bai")
        print(f"Wrote {out_tsv}")


if __name__ == "__main__":
    main()
