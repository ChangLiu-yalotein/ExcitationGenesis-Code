#!/usr/bin/env python3
"""Parser tests for jammed Gaussian eigenvalue lines and TD block selection."""
from extract_scalars_v2 import excited_states, split_floats


def test_jammed_eigenvalues_split():
    values = split_floats("-482.91077-482.91071-101.57825")
    assert values == [-482.91077, -482.91071, -101.57825]
    spaced = split_floats(" -0.21000  0.03450")
    assert spaced == [-0.21, 0.0345]


def test_last_complete_td_block_is_not_mixed():
    text = """
 Excited State   1:      Singlet-A      2.0000 eV  619.92 nm  f=0.1000
 Excited State   2:      Singlet-A      3.0000 eV  413.28 nm  f=0.2000
 Excited State   1:      Singlet-A      2.5000 eV  495.94 nm  f=0.3000
 Excited State   2:      Singlet-A      2.6000 eV  476.86 nm  f=0.4000
 Excited State   3:      Singlet-A      2.7000 eV  459.20 nm  f=0.5000
 Excited State   4:      Singlet-A      2.8000 eV  442.80 nm  f=0.6000
 Excited State   5:      Singlet-A      2.9000 eV  427.53 nm  f=0.7000
"""
    states, label = excited_states(text)
    assert label == "last_complete_block"
    assert states[1]["eV"] == 2.5
    assert states[2]["eV"] == 2.6
    assert 2.0 not in {row["eV"] for row in states.values()}


if __name__ == "__main__":
    test_jammed_eigenvalues_split()
    test_last_complete_td_block_is_not_mixed()
    print("scalar_parse_ok")
