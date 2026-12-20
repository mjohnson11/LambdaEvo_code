## Whole-genome sequencing workflow

Noting the order of operations here

Before this, got the reference set up and annotated it with isescan.py (see ../references/reference_work.ipynb)

1) run `run_breseq_round_1.py` in batches.
2) run `run_gd_merge.py`
3) run `run_breseq_round_2.py` in batches.
4) run `cross_contam_exclusion_for_WGS.py` (requires barcode data is already processed)
5) run `process_mutations.py`
6) run `run_sam2codfreq.py`

`kmer_counter2.py` can be run separately to get rough kmer counts. See also ../notebooks/misalignment_work.ipynb