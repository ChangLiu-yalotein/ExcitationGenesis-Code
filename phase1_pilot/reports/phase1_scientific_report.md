# Phase 1 pilot readout

Date: 2026-12-12. No Gaussian job was submitted. Running historical jobs were left alone.

## What was read

Eleven molecules have excitation JSON, B3LYP metadata, and PM6 JSON. `D213_A711` has a source record and an empty PM6 directory, not a finished calculation.

`excited_states_summary` contains only energy, wavelength, and oscillator strength for roots 1-5. Hole-electron indexes, fragment fractions, IFCT, Coulomb attraction, and the transition dipole are stored once, for the analyzed root, which is root 1. They are not S2-S5 data. `Q_A_to_D_au` and `net_CT_D_to_A_au` are null in these files and were left missing.

No NTO file or cube file is in the eleven TDDFT directories that were listed. Same-state matching was therefore not calculated. The interaction table is a lowest-root table and, for energy and oscillator strength, also a root-index table. It is not a character-matched table.

B3LYP HOMO, LUMO, and gap come from DFT `metadata.json`. PM6 orbital energies are stored on separate rows because they are not the same eigenvalues.

## Endpoint definition

For a panel, `y00` is the reference donor with A709, `y10` is the edited donor with A709, `y01` is the reference donor with A711, and `y11` is the edited donor with A711.

- P2 reference donor D330, edited donor D191.
- P3 reference donor D348, edited donor D218.
- P1 reference donor D213, edited donor D285. `y01` is missing, so every P1 interaction is incomplete.

`I = y11 - y10 - y01 + y00`. There is one geometry per ID. No confidence interval is reported.

## Lowest-root S1 excitation energy

Values are in eV.

| Panel | y00 | y10 | y01 | y11 | donor edit on A709 | donor edit on A711 | I |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P2 | 2.521 | 2.4513 | 2.5211 | 2.8985 | -0.0697 | 0.3774 | 0.4471 |
| P3 | 2.8139 | 2.6818 | 2.7976 | 2.654 | -0.1321 | -0.1436 | -0.0115 |

P2 changes sign between the two acceptors. P3 does not, and its interaction is much smaller. This is not evidence of an LE/CT root crossing. P2 S1 oscillator strengths are 0.014, 0.0143, 0.001, and 0.0001 for y00, y10, y01, and y11. The drop tracks the acceptor change. Oscillator strength alone does not identify the state.

## Chemical meaning of these edits

Frozen library lines:

- D330 `c1ccc2c(c1)N[A]c1cc(F)ccc1O2`
- D191 `c(OC)1ccc2c(c1)N[A]c1ccccc1O2`
- D348 `c1ccc2c(c1)N[A]c1ccc(F)cc1S2`
- D218 `c1c(OC)cc2c(c1)N[A]c1ccccc1S2`
- D213 `c1c(F)cc(N[A]c2ccccc2)cc1`
- D285 `c1ccc(N[A]c2cc(OC)ccc2)cc1`
- A709 `Fc1ccc2nsnc2c1[A]`
- A711 `COc1ccc2nsnc2c1[A]`

A709 and A711 are the same benzothiadiazole site with F replaced by methoxy. The three donor pairs are not same-ring substitutions: the fluorine and the methoxy sit on different rings. They are scaffold-matched formulas, not certified single-site matched pairs.

An automated scan found five donor pairs that each have one F, one methoxy, the same stripped parent, the same graph distance to `[A]`, and both A709 and A711 present in the 76,992-ID list. One readable pair is D188 `c(F)1ccc2c(c1)N[A]c1ccccc12` and D262 `c1cc(OC)c2c(c1)N[A]c1ccccc12`. That pair is a candidate, not a certified replacement for P1, because the atom map was not checked.

## D213_A711

Source SMILES: `COc1ccc2nsnc2c1N(c1ccccc1)c1cccc(F)c1`.

The mol block has 39 atoms: C19 O1 N3 S1 F1 H14. `build_reference_mol` labels 14 donor atoms and 11 acceptor atoms and leaves 20 atoms unknown. After explicit hydrogens are removed, 25 heavy atoms remain and 6 aromatic carbons, indexes 12-17, are still unknown. Those six carbons are one phenyl ring bound to the amine nitrogen.

The donor query has two benzene-substructure matches. `GetSubstructMatch` keeps only the first. On A711 that first match uses the all-carbon ring of benzothiadiazole as the donor's second phenyl, overlaps the acceptor match on six atoms, and never labels the real N-phenyl. The same donor also has two matches on the successful D213_A709 structure, so a passed provenance flag does not prove the partition is unique.

No calculation input was written and the match threshold was not relaxed. The repair, if one is authorized later, is to require a unique, non-overlapping donor/acceptor partition tied to the `[A]` bond. It is not to assign the unknown atoms by hand.

## What was not recounted

The REST18387 census dated 2026-11-24 was not rerun. Cube array 43168702 was still running, so a new coverage number would have been incomplete. The 1.14 billion ID cycles were not written out.
