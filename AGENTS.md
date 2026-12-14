# ExcitationGenesis agent rules

These rules stay in force. Do not ask again before applying them.

## Scheduling

Test jobs may run one task per molecule, with the concurrency equal to the test size:

- 5 tests, concurrency 5
- 10 tests, concurrency 10
- 50 tests, concurrency 50
- 500 tests, concurrency 500

Formal production of thousands to millions of tasks uses at most 1000 concurrent ExcitationGenesis production tasks across all arrays. Split arrays at the cluster limit. Do not put `%1000` on every array if that would exceed 1000 running production tasks in total. Slurm and the project allocation still decide how many of those 1000 actually start.

A protocol that has already passed scientific QA and an engineering check goes straight to production. Repeat the 3-to-10 pilot only when the method, element range, conformer protocol, or compute environment changes.

Do not cancel or resubmit a job that is already queued or running. As of the V0.5 handoff, leave `43509015` (80 DFT/TDDFT) and `43509099` (402 PM6) alone.

## Science

- Keep charge, multiplicity, functional, basis, and state labels explicit.
- A stationary point is not automatically a minimum. Record that distinction.
- `archive_overlap=UNKNOWN` means the structure was not matched to the 76,992 historical molecules. Do not call it globally new.
- Dedup against Genesis batches is not historical dedup. Historical matching needs the real component graph and assembly rule, not the current candidate number.
- Do not download historical CHK, NPZ, or cube files onto this project just to deduplicate.
- Do not fill missing quantum values with zero.
- Do not treat a rule screen as a trained chemist or a hallucination model as trained if no model was trained.
- ExcitationNexus V5.3.1 weights are not an input to this project.
- Do not touch `rest18387`, `liu-speedup`, or other first-project jobs.

## Chemical identity

The frozen V0.3, V0.4, and V0.5 enumerators look up `counterparts` and then invert the side again, so they assemble D–D and A–A. Leave those JSONL files unchanged as evidence. V0.1.0 and V0.2 do not have that second inversion. The corrected enumerator is `release_v0.6.2/enumerate_da.py`: `other_ids = counterparts[side]`, with an assertion that the partner side differs. Completed same-side calculations stay as a control set. They are not the covalent D–A training set, and they are not deleted.

`excitationgenesis-scalars-v1` is exploratory. Job `43517078` failed on jammed Gaussian eigenvalues and must not be rerun as the formal extract. `release_v0.6.2/extract_scalars_v2.py` is an audit extract only. A shared directory is not a calculation lineage, and a letter pair is not `certified_hetero`.

Do not treat `same_tree` or the first letters of `parent` and `fixed` as a finished identity. V0.6.3 records `ROLE_LETTER_ONLY`, and it verifies PM6 to DFT and DFT to TDDFT by coordinates. `training_eligible` stays false while the graph and conformer binding are unchecked. V0.2 identities live in `provenance.json`, not only `atom_identity.json`.

Do not cancel the running DFT task `43509015_80` (`EGV04B_004`). Do not start a new 10,000-molecule Gaussian batch until this identity gate is clean.

## What a new molecule must keep

For every new conformer and electronic state, keep the SMILES, donor/acceptor origin, edit operation, site, atom map, RDKit conformer protocol and seed, Gaussian input, log, optimized geometry, checkpoint, and the QA record. Generate FCHK, cube, or response files when a later analysis needs them. Keep the failure record when a candidate or job fails.

## Storage

- HOME `/home/h3/yali862c/ExcitationGenesis`: code, Slurm scripts, protocols, light indexes, QA reports.
- Phase 2 workspace `/data/horse/ws/yali862c-eg_phase2_20261212`: CHK, FCHK, cubes, large databases, Gaussian logs, scratch. Extend this workspace before 2027-01-11.
- Commit and push code and light reports to `ChangLiu-yalotein/ExcitationGenesis-Code` on `main`. Do not `git add -A` and do not force-push.
- From V0.7.6, new selected archives go only to Quark, under `HPC_molecule_backup/ExcitationGenesis/`. Do not start another Baidu upload. Historical Baidu objects stay where they are.
- Do not edit ExcitationNexus upload scripts or its data. Do not print or commit Quark tokens.

## Selected-feature archive policy

This section overrides every earlier instruction to upload raw Gaussian assets or to add new Baidu archives.

- CHK, FCHK, WFN, WFX, RWF, LOG, and GJF stay on `/data/horse/ws/yali862c-eg_phase2_20261212`. They are not a cloud payload.
- Quark receives checked derived records: structures, certified PM6/DFT/TDDFT features, NTO and electron-hole derivatives, required cubes, K234, edit-response pairs, mechanism results, and QA manifests.
- Use `release_v0.7.6/upload_quark.py`. It reuses `/home/h3/yali862c/.local/share/quarkclouddrive_official/skills/quarkclouddrive/scripts/quark-drive.cjs` and the saved config. Do not log in again or refresh the token.
- The Quark tree is `01_Chemical_Genome` through `10_Legacy_Features`, beside the existing ExcitationNexus backup, not inside it.
- Leave `v05_finished.tar` (13.78 GB), `v05_backup_manifest.sha256`, and `v05_closeout.json` on Baidu. Do not download that raw archive just to copy it.
- Copy only the existing small selected-feature packs and their SHA256 files to `10_Legacy_Features`.
- A remote size match and a local SHA256 are both required before an upload is called successful. Do not delete workspace files after upload.
- Feature gates remain `release_v0.6/package_policy.py` and `release_v0.6.2/package_policy.py`. The REST18387 scripts are not edited.
- The old `phase2_production/slurm/upload_*.sbatch` scripts now exit before contacting Baidu.
