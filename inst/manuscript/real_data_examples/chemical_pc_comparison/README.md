# Chemical inputs and released RNA Fingerprinting comparator

These scripts provide the external inputs to `../figure6_revision/`.
Run them in Slurm with account/QoS `fdfm_caris_ben` and the project R module.
Raw objects and package libraries remain in scratch.

1. `prepare_inputs.R <gwps-library> <sciplex-rds> <output-rds>` loads the
   released GWPS dictionary and public sci-Plex K562 24-hour object
   (`GSM4150378_sciPlex3_K562_24hrs.RDS`) and creates the aligned dictionary,
   response keys, and annotations. This input preparation was extracted
   unchanged from the earlier package-version workflow.
2. `prepare_full_sct_raw_job.sh` runs `prepare_full_sct_raw.R` to normalize
   the full sci-Plex object before restricting it to the 7720 shared genes.
   This produces the input used by Figure 6. Set `CHEM_PROCESSED_DATA`,
   `CHEM_SCIPLEX_RDS`, `CHEM_GWPS_RLIB`, and `CHEM_PC_ROOT` as needed.
3. `official_pipeline_job.sh` runs `official_pipeline.R` with the pinned
   released RNA Fingerprinting and data-package sources. Its output is the
   comparator used in the manuscript. The script records and checks source
   commits, response identities, normalization, and dictionary dimensions.

The launchers retain the existing scratch defaults for data and libraries.
`figure6_revision/prepare_job.sh` consumes the full-SCT input from step 2;
its aggregation consumes the released pipeline output from step 3.
The former PC-only pilots, preprocessing audits, and unused figure layouts
are excluded from Git.
