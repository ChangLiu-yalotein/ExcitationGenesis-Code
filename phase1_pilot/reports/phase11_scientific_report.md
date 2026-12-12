# Phase 1.1 scientific identity audit

Date: 2026-12-12. No Gaussian job was submitted. Historical ExcitationNexus files were not modified.

This note freezes the lowest-root S1 responses, corrects the same-site classification, and records the fragment-provenance screen of all 76,992 assembled IDs.

## Lowest-root responses

Values are vertical excitation energies in eV, read again from the Gaussian TDDFT logs. `I = y11 - y10 - y01 + y00`. There is one geometry per ID. These are lowest-root and root-index responses, not character-matched electronic states. No confidence interval is reported.

P2 uses reference donor D330 and edited donor D191. P3 uses D348 and D218. Both use reference acceptor A709 and edited acceptor A711.

| Panel | y00 | y10 | y01 | y11 | D edit on A709 | D edit on A711 | A edit on Dref | A edit on Dedit | I |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P2 | 2.5210 | 2.4513 | 2.5211 | 2.8985 | -0.0697 | +0.3774 | +0.0001 | +0.4472 | +0.4471 |
| P3 | 2.8139 | 2.6818 | 2.7976 | 2.6540 | -0.1321 | -0.1436 | -0.0163 | -0.0278 | -0.0115 |

On P2 the two donor-edit responses have opposite signs, -0.0697 eV on A709 and +0.3774 eV on A711. The two acceptor-edit responses do not: +0.0001 eV on D330 and +0.4472 eV on D191. The interaction is +0.4471 eV. The interaction term itself does not change sign.

On P3 both donor edits are negative (-0.1321 and -0.1436 eV) and both acceptor edits are negative (-0.0163 and -0.0278 eV). The interaction is -0.0115 eV. That small value is not a claim of additivity.

P1 remains incomplete because `D213_A711` has no finished excitation log. Its port mapping is symmetry-equivalent with one fragment partition, but the legacy first-match labeler still leaves atoms unmatched.

## Same-site correction

Stripping one terminal F or methoxy and canonicalizing the remaining core with the assembly port and the substituted carbon mapped shows four same-site pairs:

| Pair | Classification | Shared stripped core |
| --- | --- | --- |
| D330 / D191 | same_site_terminal_substitution | `c1ccc2c(c1)Oc1cc[cH:2]cc1[NH:1]2` |
| D348 / D218 | same_site_terminal_substitution | `c1ccc2c(c1)Sc1c[cH:2]ccc1[NH:1]2` |
| D213 / D285 | same_site_terminal_substitution | `c1ccc([NH:1]c2ccc[cH:2]c2)cc1` |
| A709 / A711 | same_site_terminal_substitution | `c1c[cH:2][cH:1]c2nsnc12` |
| D188 / D262 | substituent_on_different_site_or_different_core | `different` |

The earlier pilot note treated the three donor pairs as different-ring edits because the substituent is written on opposite rings of the raw SMILES. After the port is fixed, those rings are equivalent for D330/D191, D348/D218, and D213/D285. A709/A711 is a same-site F to methoxy replacement on benzothiadiazole.

D188/D262 is not a replacement quartet. Both are mono-substituted carbazoles, and both substituents are three bonds from the nitrogen, but the stripped cores differ. On D188 (`c(F)1ccc2c(c1)N[A]c1ccccc12`) the substituted carbon has two non-bridgehead CH neighbors. On D262 (`c1cc(OC)c2c(c1)N[A]c1ccccc12`) the substituted carbon is bonded to a bridgehead. The four A709/A711 logs exist, and they are still not a same-site F/OMe experiment.

## Provenance screen

All 76992 assembled graphs were classified in 62.579 s. Match enumeration is capped at 8 automorphisms.

| Graph status | Count |
| --- | ---: |
| UNIQUE_MAPPING | 18403 |
| SYMMETRY_EQUIVALENT | 58588 |
| CROSS_FRAGMENT_AMBIGUITY | 1 |

The only cross-fragment ID is `D183_A711`. It has 2 donor/acceptor partitions in 4 observed matches. D183 already contains a methoxy-benzothiadiazole (`c3c(OC)ccc4nsnc34`) while its port is on a thiophene. A711 is the same methoxy-benzothiadiazole (`COc1ccc2nsnc2c1[A]`), so an automorphism can swap the embedded unit with the attached acceptor. D183_A709 does not do this: A709 is the fluoro analogue, and that assembly stays symmetry-equivalent with a legacy match that agrees.

The legacy first-match labeler agrees on 76831 IDs and disagrees on 161 IDs. Those 161 mismatches come from 93 donor families. Counts of 4: D374, D396, D399, D428. Counts of 3: D501, D507, D510, D511, D512. The other 84 families contribute one or two IDs. The full count is `phase1_pilot/analysis/legacy_mismatch_by_donor.json`.

`D213_A711` and `D213_A709` are both SYMMETRY_EQUIVALENT with one fragment partition. The legacy labeler still fails on `D213_A711`. A passed historical flag does not certify the old atom labels.

## What was not recovered

S2-S5 NTO, transition-density, and fragment-CT labels were not recovered. The TDDFT log has CI coefficients and the DFT fchk has orbitals, but the excited-state fchk required by the existing Multiwfn extractor is absent. No formchk or Gaussian job was run.

S2-S5 excitation energies are present in the logs, but S2-S5 NTO, transition-density, and fragment-CT labels are absent. No excited-state FCHK was found for the tested P2 molecule, and no `formchk` or Gaussian job was run.

## Figures

Figure 1 uses the 2026-11-24 batch census, not a new filesystem recount. REST18387 is only partly terminated. Figure 2 uses the log values above and has no error bars.

New Gaussian work remains zero. The smallest later postprocessing, only if it is authorized, is an excited-state `formchk` plus Multiwfn or TheoDORE on the existing P2 TDDFT checkpoints.
