#!/usr/bin/env python3
"""Write Phase 1.1 figures and the scientific report from the saved audit."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path("/home/h3/yali862c/ExcitationGenesis")
AUDIT = json.loads((ROOT / "phase1_pilot/analysis/phase11_audit.json").read_text())
COVERAGE = json.loads((ROOT / "phase0_audit/reports/batch_coverage.json").read_text())
FIGURES = ROOT / "figures"
SOURCE = FIGURES / "source_data"
REPORT = ROOT / "phase1_pilot/reports/phase11_scientific_report.md"


def s1(panel: str) -> dict:
    for table in AUDIT["responses"]:
        if table["panel"] == panel:
            return table["states"][0]
    raise KeyError(panel)


def write_figure1() -> None:
    batches = ["H7316", "f1753", "Q1160", "REST18387"]
    series = [
        ("pm6_normal_termination", "PM6"),
        ("dft_success", "DFT"),
        ("tddft_normal_termination", "TDDFT"),
    ]
    SOURCE.mkdir(parents=True, exist_ok=True)
    with (SOURCE / "figure1_coverage.csv").open("w") as handle:
        handle.write("batch,quantity,count,target,fraction,census\n")
        for name in batches:
            item = COVERAGE["batches"][name]
            target = item["target"]
            for key, label in series:
                fraction = item[key] / target
                handle.write(f"{name},{label},{item[key]},{target},{fraction:.6f},2026-11-24\n")
    screen = AUDIT["screen"]["graph_status"]
    with (SOURCE / "figure1_provenance.csv").open("w") as handle:
        handle.write("status,count\n")
        for key in ("UNIQUE_MAPPING", "SYMMETRY_EQUIVALENT", "CROSS_FRAGMENT_AMBIGUITY"):
            handle.write(f"{key},{screen[key]}\n")

    fig, axes = plt.subplots(1, 2, figsize=(10.4, 4.2))
    ax = axes[0]
    x = np.arange(len(batches))
    width = 0.24
    colors = ["#1f4e79", "#c47b2b", "#4e7d6b"]
    for offset, (key, label), color in zip((-width, 0, width), series, colors):
        values = [
            COVERAGE["batches"][name][key] / COVERAGE["batches"][name]["target"]
            for name in batches
        ]
        ax.bar(x + offset, values, width=width, color=color, label=label)
    ax.set_xticks(x)
    ax.set_xticklabels(batches)
    ax.set_ylim(0, 1.08)
    ax.set_ylabel("Fraction of batch target")
    ax.set_title("Historical termination coverage")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    labels = ["Unique", "Symmetry\nequivalent", "Cross-fragment\nambiguity"]
    keys = ["UNIQUE_MAPPING", "SYMMETRY_EQUIVALENT", "CROSS_FRAGMENT_AMBIGUITY"]
    counts = [screen[key] for key in keys]
    ax.bar(labels, counts, color=["#1f4e79", "#8aa0b4", "#9b3a2f"])
    ax.set_yscale("log")
    ax.set_ylabel("Assembled IDs")
    ax.set_title("Fragment partition of 76,992 IDs")
    for xpos, count in enumerate(counts):
        ax.text(xpos, count * 1.15, f"{count:,}", ha="center", va="bottom", fontsize=8)
    ax.set_ylim(0.7, max(counts) * 4)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout()
    fig.savefig(FIGURES / "figure1_coverage_provenance.png", dpi=160)
    plt.close(fig)


def write_figure2() -> None:
    panels = ["P2", "P3"]
    records = {name: s1(name) for name in panels}
    with (SOURCE / "figure2_phase11_s1.csv").open("w") as handle:
        handle.write(
            "panel,y00,y10,y01,y11,"
            "donor_edit_on_A709,donor_edit_on_A711,"
            "acceptor_edit_on_reference_donor,acceptor_edit_on_edited_donor,interaction\n"
        )
        for name, row in records.items():
            handle.write(
                f"{name},{row['y00']},{row['y10']},{row['y01']},{row['y11']},"
                f"{row['donor_edit_on_reference_acceptor']},{row['donor_edit_on_edited_acceptor']},"
                f"{row['acceptor_edit_on_reference_donor']},{row['acceptor_edit_on_edited_donor']},"
                f"{row['interaction']}\n"
            )

    fig, axes = plt.subplots(1, 3, figsize=(11.2, 4.0))
    ax = axes[0]
    endpoint_keys = ["y00", "y10", "y01", "y11"]
    x = np.arange(len(endpoint_keys))
    width = 0.36
    for offset, name, color in ((-width / 2, "P2", "#1f4e79"), (width / 2, "P3", "#c47b2b")):
        row = records[name]
        ax.bar(x + offset, [row[key] for key in endpoint_keys], width=width, color=color, label=name)
    ax.set_xticks(x)
    ax.set_xticklabels(["Dref/A709", "Dedit/A709", "Dref/A711", "Dedit/A711"], rotation=20, ha="right")
    ax.set_ylabel("S1 energy (eV)")
    ax.set_title("Lowest-root endpoints")
    ax.legend(frameon=False, fontsize=8)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[1]
    effect_keys = [
        ("donor_edit_on_reference_acceptor", "D edit\non A709"),
        ("donor_edit_on_edited_acceptor", "D edit\non A711"),
        ("acceptor_edit_on_reference_donor", "A edit\non Dref"),
        ("acceptor_edit_on_edited_donor", "A edit\non Dedit"),
    ]
    x = np.arange(len(effect_keys))
    for offset, name, color in ((-width / 2, "P2", "#1f4e79"), (width / 2, "P3", "#c47b2b")):
        row = records[name]
        ax.bar(x + offset, [row[key] for key, _ in effect_keys], width=width, color=color)
    ax.axhline(0, color="#444444", linewidth=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels([label for _, label in effect_keys])
    ax.set_ylabel("One-sided response (eV)")
    ax.set_title("Both edit directions")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    ax = axes[2]
    values = [records[name]["interaction"] for name in panels]
    ax.bar(panels, values, color=["#1f4e79", "#c47b2b"])
    ax.axhline(0, color="#444444", linewidth=0.6)
    ax.set_ylim(-0.12, 0.62)
    for xpos, value in enumerate(values):
        ax.text(xpos, value + (0.03 if value > 0 else -0.045), f"{value:+.4f}", ha="center", va="bottom" if value > 0 else "top", fontsize=8)
    ax.set_ylabel("Interaction I (eV)")
    ax.set_title("Quartet interaction")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.suptitle(
        "Lowest-root vertical S1 energy. Not a tracked electronic state. No error bars.",
        fontsize=9,
    )
    fig.savefig(FIGURES / "figure2_s1_responses.png", dpi=160)
    plt.close(fig)


def fmt(value: float) -> str:
    return f"{value:+.4f}"


def write_report() -> None:
    p2 = s1("P2")
    p3 = s1("P3")
    screen = AUDIT["screen"]
    by_donor = screen["legacy_mismatch_by_donor"]
    cross = screen["cross_fragment_ambiguity"][0]
    edits = AUDIT["chemical_edits"]
    lines = [
        "# Phase 1.1 scientific identity audit",
        "",
        "Date: 2026-12-12. No Gaussian job was submitted. Historical ExcitationNexus files were not modified.",
        "",
        "This note freezes the lowest-root S1 responses, corrects the same-site classification, and records the fragment-provenance screen of all 76,992 assembled IDs.",
        "",
        "## Lowest-root responses",
        "",
        "Values are vertical excitation energies in eV, read again from the Gaussian TDDFT logs. `I = y11 - y10 - y01 + y00`. There is one geometry per ID. These are lowest-root and root-index responses, not character-matched electronic states. No confidence interval is reported.",
        "",
        "P2 uses reference donor D330 and edited donor D191. P3 uses D348 and D218. Both use reference acceptor A709 and edited acceptor A711.",
        "",
        "| Panel | y00 | y10 | y01 | y11 | D edit on A709 | D edit on A711 | A edit on Dref | A edit on Dedit | I |",
        "| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
    ]
    for name, row in (("P2", p2), ("P3", p3)):
        lines.append(
            f"| {name} | {row['y00']:.4f} | {row['y10']:.4f} | {row['y01']:.4f} | {row['y11']:.4f} | "
            f"{fmt(row['donor_edit_on_reference_acceptor'])} | {fmt(row['donor_edit_on_edited_acceptor'])} | "
            f"{fmt(row['acceptor_edit_on_reference_donor'])} | {fmt(row['acceptor_edit_on_edited_donor'])} | "
            f"{fmt(row['interaction'])} |"
        )
    lines.extend([
        "",
        "On P2 the two donor-edit responses have opposite signs, -0.0697 eV on A709 and +0.3774 eV on A711. The two acceptor-edit responses do not: +0.0001 eV on D330 and +0.4472 eV on D191. The interaction is +0.4471 eV. The interaction term itself does not change sign.",
        "",
        "On P3 both donor edits are negative (-0.1321 and -0.1436 eV) and both acceptor edits are negative (-0.0163 and -0.0278 eV). The interaction is -0.0115 eV. That small value is not a claim of additivity.",
        "",
        "P1 remains incomplete because `D213_A711` has no finished excitation log. Its port mapping is symmetry-equivalent with one fragment partition, but the legacy first-match labeler still leaves atoms unmatched.",
        "",
        "## Same-site correction",
        "",
        "Stripping one terminal F or methoxy and canonicalizing the remaining core with the assembly port and the substituted carbon mapped shows four same-site pairs:",
        "",
        "| Pair | Classification | Shared stripped core |",
        "| --- | --- | --- |",
    ])
    for key in ("D330_D191", "D348_D218", "D213_D285", "A709_A711", "D188_D262"):
        row = edits[key]
        core = row["left"].get("same_site_key") if row["same_stripped_core"] else "different"
        lines.append(f"| {key.replace('_', ' / ')} | {row['classification']} | `{core}` |")
    lines.extend([
        "",
        "The earlier pilot note treated the three donor pairs as different-ring edits because the substituent is written on opposite rings of the raw SMILES. After the port is fixed, those rings are equivalent for D330/D191, D348/D218, and D213/D285. A709/A711 is a same-site F to methoxy replacement on benzothiadiazole.",
        "",
        "D188/D262 is not a replacement quartet. Both are mono-substituted carbazoles, and both substituents are three bonds from the nitrogen, but the stripped cores differ. On D188 (`c(F)1ccc2c(c1)N[A]c1ccccc12`) the substituted carbon has two non-bridgehead CH neighbors. On D262 (`c1cc(OC)c2c(c1)N[A]c1ccccc12`) the substituted carbon is bonded to a bridgehead. The four A709/A711 logs exist, and they are still not a same-site F/OMe experiment.",
        "",
        "## Provenance screen",
        "",
        f"All {screen['n_ids']} assembled graphs were classified in {screen['seconds']} s. Match enumeration is capped at 8 automorphisms.",
        "",
        "| Graph status | Count |",
        "| --- | ---: |",
        f"| UNIQUE_MAPPING | {screen['graph_status']['UNIQUE_MAPPING']} |",
        f"| SYMMETRY_EQUIVALENT | {screen['graph_status']['SYMMETRY_EQUIVALENT']} |",
        f"| CROSS_FRAGMENT_AMBIGUITY | {screen['graph_status']['CROSS_FRAGMENT_AMBIGUITY']} |",
        "",
        (
            f"The only cross-fragment ID is `{cross['molecule']}`. It has {cross['n_partitions']} "
            f"donor/acceptor partitions in {cross['n_matches_observed']} observed matches. "
            "D183 already contains a methoxy-benzothiadiazole (`c3c(OC)ccc4nsnc34`) while its port is on a thiophene. "
            "A711 is the same methoxy-benzothiadiazole (`COc1ccc2nsnc2c1[A]`), so an automorphism can swap the embedded unit with the attached acceptor. "
            "D183_A709 does not do this: A709 is the fluoro analogue, and that assembly stays symmetry-equivalent with a legacy match that agrees."
        ),
        "",
        (
            f"The legacy first-match labeler agrees on {screen['legacy_labeler']['LEGACY_AGREES']} IDs and disagrees on "
            f"{screen['legacy_labeler']['LEGACY_MAPPING_MISMATCH']} IDs. Those 161 mismatches come from {len(by_donor)} donor families. "
            "Counts of 4: D374, D396, D399, D428. Counts of 3: D501, D507, D510, D511, D512. "
            "The other 84 families contribute one or two IDs. The full count is `phase1_pilot/analysis/legacy_mismatch_by_donor.json`."
        ),
        "",
        "`D213_A711` and `D213_A709` are both SYMMETRY_EQUIVALENT with one fragment partition. The legacy labeler still fails on `D213_A711`. A passed historical flag does not certify the old atom labels.",
        "",
        "## What was not recovered",
        "",
        AUDIT["nto_recovery"]["conclusion"],
        "",
        "S2-S5 excitation energies are present in the logs, but S2-S5 NTO, transition-density, and fragment-CT labels are absent. No excited-state FCHK was found for the tested P2 molecule, and no `formchk` or Gaussian job was run.",
        "",
        "## Figures",
        "",
        "Figure 1 uses the 2026-11-24 batch census, not a new filesystem recount. REST18387 is only partly terminated. Figure 2 uses the log values above and has no error bars.",
        "",
        "New Gaussian work remains zero. The smallest later postprocessing, only if it is authorized, is an excited-state `formchk` plus Multiwfn or TheoDORE on the existing P2 TDDFT checkpoints.",
        "",
    ])
    REPORT.write_text("\n".join(lines))


def main() -> None:
    write_figure1()
    write_figure2()
    write_report()
    print(REPORT)


if __name__ == "__main__":
    main()
