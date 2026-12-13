import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from hole_electron import parse_hole_electron

FIXTURE = Path(__file__).resolve().parent / "fixtures" / "multiwfn_s1_snippet.txt"
REAL = Path("/data/horse/ws/yali862c-eg_phase2_20261212/hole_p2/D330_A709_S1.out")


def test_fixture_uses_printed_labels():
    parsed = parse_hole_electron(FIXTURE)
    assert parsed["D_index_angstrom"] == 3.936
    assert parsed["coulomb_ev"] == 3.419882
    assert parsed["Sr_index_au"] == 0.23610
    assert parsed["hole_integral"] == 0.999651
    assert parsed["text_has_result"] is True
    assert parsed["n_d_index"] == 1


def test_real_p2_output_if_present():
    if not REAL.is_file():
        return
    parsed = parse_hole_electron(REAL)
    assert parsed["D_index_angstrom"] == 3.936
    assert abs(parsed["coulomb_ev"] - 3.419882) < 1e-6
    assert parsed["hole_centroid_angstrom"][0] == -1.322926
