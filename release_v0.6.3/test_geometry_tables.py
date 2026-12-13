#!/usr/bin/env python3
from geometry_tables import gjf_coordinates, max_coordinate_delta, orientation_tables

TABLE = """
 Standard orientation:
 ---------------------------------------------------------------------
 Center     Atomic      Atomic             Coordinates (Angstroms)
 Number     Number       Type             X           Y           Z
 ---------------------------------------------------------------------
      1          6           0       -1.000000    0.000000    0.000000
      2          1           0        0.000000    0.000000    0.000000
 ---------------------------------------------------------------------
 Rotational constants (GHZ):           1.0          2.0          3.0
 12345.0 is not an atom
"""


def test_table_stops_at_the_rule_not_the_rotational_line():
    tables = orientation_tables(TABLE)
    assert len(tables) == 1
    assert tables[0][0][1:] == (6, -1.0, 0.0, 0.0)
    assert len(tables[0]) == 2


def test_identical_coordinates_have_no_delta():
    text = "title\n\n0 1\nC  -1.000000  0.000000  0.000000\nH   0.000000  0.000000  0.000000\n\n"
    coords = [(x, y, z) for _symbol, x, y, z in gjf_coordinates(text)]
    assert max_coordinate_delta(coords, [(-1.0, 0.0, 0.0), (0.0, 0.0, 0.0)]) == 0.0


if __name__ == "__main__":
    test_table_stops_at_the_rule_not_the_rotational_line()
    test_identical_coordinates_have_no_delta()
    print("geometry_tables_ok")
