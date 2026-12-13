#!/usr/bin/env python3
"""The stored V0.3-V0.5 lookup chooses the opposite list and assembles the same side."""
from pathlib import Path

def legacy_lookup(counterparts, side):
    return counterparts["A" if side == "D" else "D"]

def fixed_lookup(counterparts, side):
    chosen = counterparts[side]
    if any(other[0] == side for other in chosen):
        raise AssertionError(side)
    return chosen

def test_fix_selects_the_other_role():
    counterparts = {"D": ["A:1", "A:2"], "A": ["D:8", "D:9"]}
    assert fixed_lookup(counterparts, "D") == ["A:1", "A:2"]
    assert fixed_lookup(counterparts, "A") == ["D:8", "D:9"]
    assert legacy_lookup(counterparts, "D") == ["D:8", "D:9"]
    assert legacy_lookup(counterparts, "A") == ["A:1", "A:2"]

def test_enumerator_source_has_one_lookup():
    source = Path(__file__).with_name("enumerate_da.py").read_text(encoding="utf8")
    assert 'other_ids = counterparts[side]' in source
    assert 'counterparts["A" if side == "D" else "D"]' not in source
    assert 'engine="v0.6.2"' in source


if __name__ == "__main__":
    test_fix_selects_the_other_role()
    test_enumerator_source_has_one_lookup()
    print("partner_side_ok")
