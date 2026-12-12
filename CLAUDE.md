# ExcitationGenesis storage rules

These rules apply to every later phase.

## Where files go

- HOME `/home/h3/yali862c/ExcitationGenesis` holds source code, Slurm scripts, configuration, SMILES, small CSV/JSON/Parquet tables, audit reports, and the Git repository.
- The horse workspace `/data/horse/ws/yali862c-yali862c_density_phase1_20261108/ExcitationGenesis` holds Gaussian scratch, CHK, FCHK, wavefunctions, cubes, large feature matrices, and run caches.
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

- No new Gaussian job until a later instruction says otherwise.
- Do not cancel or edit running historical jobs.
- Do not treat the 1,141,069,850 ID-level 2x2 cycles as rows to materialize.
- Missing values stay missing. Do not fill them with zero.
- Lowest-root differences and same-state differences are separate tables.
- ExcitationNexus V5.3.1 is not a required model for this project.
