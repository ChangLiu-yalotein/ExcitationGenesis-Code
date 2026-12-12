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
