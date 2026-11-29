#!/usr/bin/env python3
"""Write tide.txt, the level of the tide tests: H + A sin(2 pi t / P) with
H = 10 m, A = 1 mm and P = 60 s, every second from 0 s to 600 s.

    make_tide.py [<file>]
"""
import math
import sys

H, A, P = 10.0, 1.0e-3, 60.0

with open(sys.argv[1] if len(sys.argv) > 1 else "tide.txt", "w") as f:
    f.write("# time (s)  surface elevation (m): 10 + 0.001 sin(2 pi t / 60 s); make_tide.py\n")
    for t in range(601):
        f.write(f"{t} {H + A * math.sin(2.0 * math.pi * t / P):.15f}\n")
