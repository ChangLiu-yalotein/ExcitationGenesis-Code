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

## What a new molecule must keep

For every new conformer and electronic state, keep the SMILES, donor/acceptor origin, edit operation, site, atom map, RDKit conformer protocol and seed, Gaussian input, log, optimized geometry, checkpoint, and the QA record. Generate FCHK, cube, or response files when a later analysis needs them. Keep the failure record when a candidate or job fails.

## Storage

- HOME `/home/h3/yali862c/ExcitationGenesis`: code, Slurm scripts, protocols, light indexes, QA reports.
- Phase 2 workspace `/data/horse/ws/yali862c-eg_phase2_20261212`: CHK, FCHK, cubes, large databases, Gaussian logs, scratch.
- Commit and push code and light reports to `ChangLiu-yalotein/ExcitationGenesis-Code` on `main`. Do not `git add -A` and do not force-push.
- Large batches go to Baidu only through an already authorized uploader, with a manifest and SHA256. Do not delete workspace files before the remote check succeeds. If Baidu is not logged in, say so and keep the files on the workspace.
