# ExcitationGenesis storage rules

These rules apply to every later phase.

## Where files go

- HOME `/home/h3/yali862c/ExcitationGenesis` holds source code, Slurm scripts, configuration, SMILES, small CSV/JSON/Parquet tables, audit reports, and the Git repository.
- The phase 1 horse workspace `/data/horse/ws/yali862c-yali862c_density_phase1_20261108/ExcitationGenesis` holds the earlier audit artifacts.
- The current production workspace `/data/horse/ws/yali862c-eg_phase2_20261212` holds new Gaussian scratch, CHK, FCHK, wavefunctions, cubes, large candidate databases, and run caches.
- Do not write those large artifacts into HOME.
- Historical ExcitationNexus files are read-only. Do not delete or overwrite them.
- Paths live in `config/paths.json`. Do not hard-code a second copy of a workspace path inside a new script when that file already has the path.

## Backups

- GitHub repository: `ChangLiu-yalotein/ExcitationGenesis-Code`, private, branch `main`.
- Commit and push after a tested code change. Do not `git add -A` and do not force-push.
- Tag a phase only after its report and the light result index are in the commit.
- Baidu uploads, when used, must go through an existing authorized workflow, store a manifest and SHA256, and must not delete local files before the remote check succeeds.
- The horse workspace expires. Check `ws_list` before a large submission. As of the Phase 1 setup it expires on 2027-01-11 and had 9 extensions left.

## Science boundary

- Do not cancel running jobs. A validated PM6, DFT, or TDDFT protocol may be submitted under the concurrency rules in `AGENTS.md`. A new method, element range, or conformer protocol still needs its own small pilot.
- Do not cancel or edit running historical jobs.
- Do not treat the 1,141,069,850 ID-level 2x2 cycles as rows to materialize.
- Missing values stay missing. Do not fill them with zero.
- V0.3–V0.5 candidate libraries are frozen. Their partner lookup assembles same-side D–D and A–A pairs. The fix is a new V0.6.2 enumerator, not an in-place edit. Same-side results stay as controls and are not the main D–A training set.
- Scalar schema v1 is exploratory. Formal features use schema v2, per-channel status, and `training_eligible` only for certified hetero pairs.
- Lowest-root differences and same-state differences are separate tables.
- ExcitationNexus V5.3.1 is not a required model for this project.


## Production schedule

Test concurrency equals the number of test tasks: 5, 10, 50, or 500. Formal production of 10000, 100000, or 1000000 tasks uses one shared cap of 1000 concurrent ExcitationGenesis production tasks. Arrays that would exceed the cluster array length are split, and the splits share that cap. Slurm and the project quota can run fewer than the cap. They are not a reason to add a second manual cap such as `%4` or `%6` on a protocol that has already passed QA.

`43509015` and `43509099` stay as submitted. The V0.5 enumeration failure `43509017` was `ModuleNotFoundError: grammar_v04` because `enumerate_v05.py` did not put `release_v0.4` on `sys.path`.

Before a production batch of tens or hundreds of thousands of new molecules, match full molecular graphs against the verified historical assembly index. `NEW_RELATIVE_TO_GENESIS` only means the SMILES was absent from the 204-structure Genesis exclusion list. `UNKNOWN_ARCHIVE_OVERLAP` stays unknown.

## Selected-feature archive policy

This section overrides every earlier instruction to upload raw Gaussian assets.

- CHK, FCHK, WFN, WFX, RWF, LOG, and GJF stay on `/data/horse/ws/yali862c-eg_phase2_20261212`. They are not a Baidu payload.
- Baidu receives only checked derived records: JSON now, and later NPZ, Parquet, or cubes that pass their own QA.
- The client and credential already used by ExcitationNexus are reused. The credential file stays in its private directory and is never committed.
- A raw archive that already reached `/HPC_molecule_backup/ExcitationGenesis/v05_closeout_20261213/v05_finished.tar` is left in place. It is not deleted from either side.
- Feature code lives in `release_v0.6/package_policy.py` and `release_v0.6/extract_scalars.py`. The REST18387 scripts are not edited.
- V0.6.2 checks live in `release_v0.6.2/package_policy.py` and `release_v0.6.2/extract_scalars_v2.py`.
