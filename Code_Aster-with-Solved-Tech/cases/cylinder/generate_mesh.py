"""Generate the 500 by 1000 element quarter annulus in ASTER text format."""

import sys
from pathlib import Path
from math import sin, cos, pi

nr, na = 500, 1000


def node(i, j):
    return f"N{j*(nr+1)+i+1}"


with Path(sys.argv[1]).open("w") as f:

    def wr(s):
        f.write(s + "\n")

    wr("TITRE\n Thick pressurised cylinder quadrant\nFINSF\nCOOR_2D")
    for j in range(na + 1):
        t = pi * j / (2 * na)
        for i in range(nr + 1):
            a = 1 + i / nr
            wr(f"{node(i,j)} {a*cos(t):.13e} {a*sin(t):.13e}")
    wr("FINSF\nQUAD4")
    for j in range(na):
        for i in range(nr):
            wr(f"Q{j*nr+i+1} {node(i,j)} {node(i+1,j)} {node(i+1,j+1)} {node(i,j+1)}")
    wr("FINSF\nSEG2")
    for i in range(nr):
        wr(f"T{i} {node(i+1,na)} {node(i,na)}")
        wr(f"B{i} {node(i,0)} {node(i+1,0)}")
    for j in range(na):
        wr(f"I{j} {node(0,j+1)} {node(0,j)}")
    wr("FINSF")
    for group, letter, n in [("TOP", "T", nr), ("BOTTOM", "B", nr), ("INNER", "I", na)]:
        wr("GROUP_MA\n" + group)
        for i in range(0, n, 6):
            wr(" ".join(f"{letter}{j}" for j in range(i, min(i + 6, n))))
        wr("FINSF")
    wr("GROUP_NO\nTIP\n" + node(nr, 0) + "\nFINSF\nFIN")
