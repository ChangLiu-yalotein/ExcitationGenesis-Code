# ExcitationGenesis Phase 2.1 overnight status

Writable workspace: /data/horse/ws/yali862c-eg_phase2_20261212
The older density workspace is mounted read-only and is not used for new files.

| Job | Slurm ID | State |
| --- | --- | --- |
| Chemical genome | 43497437 | running at the time of this note |
| S1-S5 scalar extraction, 40 chunks, 6 at a time | 43497438 | running; finished chunks had no missing logs |
| Provenance cap-8 then cap-64 | 43497439 | completed, exit 0 |
| P2 formchk | 43497440 | completed, exit 0; four CAM-B3LYP fchks |
| P2 S1-S5 hole-electron | 43497471 | submitted after correcting the Multiwfn input |
| 100-molecule expansion gate | 43497472 | waits for 43497471 and submits only if S1 matches history |
| 500-molecule gate | created by 43497472 only if the 100 pass | not started |
| Same-site S1 quartet atlas | 43497473 | waits for 43497437 and 43497438 |
| New Gaussian SCF/TDDFT or torsion | none | blocked |

Provenance covered 76,992 IDs. The only cross-fragment case is D183_A711. Legacy mismatches remain 161 molecules across 93 donors. 21,135 assemblies hit the 8-match cap; 17,529 of those resolved to one fragment partition at 64 matches. The remaining 3,606 still hit the 64-match cap but showed only one observed partition, so they are not additional cross-fragment ambiguities.

Formchk succeeded for D330_A709, D191_A709, D330_A711, and D191_A711. All four fchks are CAM-B3LYP. The first Multiwfn call stopped because its input sequence ended before the grid and Coulomb steps. That was not a method mismatch. NTO weights are not launched: the certified historical path is hole-electron analysis, and there is no checked NTO menu sequence in the old extractor.

Running ExcitationNexus jobs were not cancelled or modified.
Historical Baidu uploads already in the queue were not duplicated.
