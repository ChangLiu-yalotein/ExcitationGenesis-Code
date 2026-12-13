# ExcitationGenesis

Quantum-context-dependent chemical editing for organic donor-acceptor monomers.
This repository is the code and light-data record. Checkpoints, wavefunctions, cubes, and scratch stay on the horse workspace and are not committed.

## Layout

- `config/paths.json` points at HOME, the workspace, the frozen component library, and the historical ID list.
- `phase0_audit/` is a verified copy of the 2026-12-12 read-only asset audit.
- `phase1_pilot/` has the extractor and the first property and interaction tables.
- `phase2_atlas/` holds chemical-edit candidates. It does not store the expanded ID-cycle list.
- `figures/source_data/` holds the tables behind the first real figures.

## Run the Phase 1 extractor

```bash
/software/rapids/r23.10/Anaconda3/2023.07-2/bin/python phase1_pilot/scripts/extract_phase1.py
```

The script only reads existing JSON and mol blocks. It does not submit Gaussian.

## Storage

See `CLAUDE.md`. HOME is the working copy for code and small tables. The workspace is for large quantum files. GitHub is the private code remote. Baidu, when an authorized uploader already exists, is for large archives after a checksum check.


## Production

PM6, DFT, and TDDFT for a protocol that has already passed QA are submitted as Slurm arrays. Test batches use one concurrent slot per task. Formal production uses at most 1000 concurrent ExcitationGenesis tasks in total:

```bash
#SBATCH --array=1-10000%1000
```

If the cluster rejects an array of that length, split it and keep the sum of the running production tasks at or below 1000. See `AGENTS.md` for the standing schedule, deduplication labels, and storage split. Large quantum files stay on `/data/horse/ws/yali862c-eg_phase2_20261212`.

## Selected-feature archive policy

This section overrides every earlier instruction to upload raw Gaussian assets.

- CHK, FCHK, WFN, WFX, RWF, LOG, and GJF stay on `/data/horse/ws/yali862c-eg_phase2_20261212`. They are not a Baidu payload.
- Baidu receives only checked derived records: JSON now, and later NPZ, Parquet, or cubes that pass their own QA.
- The client and credential already used by ExcitationNexus are reused. The credential file stays in its private directory and is never committed.
- A raw archive that already reached `/HPC_molecule_backup/ExcitationGenesis/v05_closeout_20261213/v05_finished.tar` is left in place. It is not deleted from either side.
- Feature code lives in `release_v0.6/package_policy.py` and `release_v0.6/extract_scalars.py`. The REST18387 scripts are not edited.
- V0.3–V0.5 enumerations are frozen because they assembled same-side partners. Correct D–A enumeration is `release_v0.6.2/enumerate_da.py`. Formal scalar rows are schema v2 from `release_v0.6.2/extract_scalars_v2.py`; schema v1 is not a training set.
