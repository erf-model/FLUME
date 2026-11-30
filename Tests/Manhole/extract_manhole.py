#!/usr/bin/env python3
"""Extract the no-grate tests of the CO-UDlabs manhole data set to a CSV file.

usage: extract_manhole.py <combination.xlsx> <manhole_ng.csv>

combination.xlsx is a file of the Zenodo record 10.5281/zenodo.10683906
(README.md, "Data and acknowledgements"). Two of its sheets are read:

  NG_NSF  no grate, no surface inflow: test, Q3, Q4, Q1, -, depth, p_up, p_down
  NG_SF   no grate, surface inflow:    test, Q3, Q4, Q1, Q2, -, depth, p_up, p_down

Flows are in l/s, depths and pressure heads in mm, as in the sheets. Q1 and
the depth of the NG_NSF sheet hold the placeholder 0.1; they are written as
0, as there is no surface inflow. Rows with no flow are left out. Needs
openpyxl. Run with python3 -I, as the workbook is downloaded data.
"""
import csv
import sys

import openpyxl

FIELDS = ("series", "test", "q3_lps", "q4_lps", "q1_lps", "q2_lps",
          "depth_mm", "p_up_mm", "p_down_mm")


def rows(wb, sheet):
    """Yield the tests of one sheet as dictionaries of FIELDS."""
    sf = sheet.endswith("_SF")
    for r in wb[sheet].iter_rows(min_row=5, values_only=True):
        r = r[1:]                       # the first column is empty
        if not r or not r[0] or not isinstance(r[1], (int, float)):
            continue
        if sf:
            q3, q4, q1, q2, depth, p_up, p_down = r[1], r[2], r[3], r[4], r[6], r[7], r[8]
        else:
            q3, q4, q1, q2, depth, p_up, p_down = r[1], r[2], 0.0, 0.0, 0.0, r[6], r[7]
        yield {"series": sheet, "test": str(r[0]).strip(), "q3_lps": q3, "q4_lps": q4,
               "q1_lps": q1, "q2_lps": q2, "depth_mm": depth, "p_up_mm": p_up,
               "p_down_mm": p_down}


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    wb = openpyxl.load_workbook(sys.argv[1], data_only=True, read_only=True)
    out = [t for sheet in ("NG_NSF", "NG_SF") for t in rows(wb, sheet)]
    for t in out:
        for k in FIELDS[2:]:
            if not isinstance(t[k], (int, float)):
                sys.exit(f"extract_manhole.py: {t['series']} {t['test']}: {k} is not a number")
    with open(sys.argv[2], "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, lineterminator="\n")
        w.writeheader()
        for t in out:
            w.writerow({k: (f"{t[k]:.6g}" if isinstance(t[k], float) else t[k]) for k in FIELDS})
    n = {s: sum(t["series"] == s for t in out) for s in ("NG_NSF", "NG_SF")}
    print(f"extract_manhole.py: {n['NG_NSF']} NG_NSF and {n['NG_SF']} NG_SF tests to {sys.argv[2]}")


if __name__ == "__main__":
    main()
