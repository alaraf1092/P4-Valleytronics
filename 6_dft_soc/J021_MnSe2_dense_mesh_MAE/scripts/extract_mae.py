from pathlib import Path
from decimal import Decimal
import csv
import re
import sys

r1 = Path(sys.argv[1])
r2 = Path(sys.argv[2])
out = Path(sys.argv[3])

cases = {
    "X42": (r1 / "soc_x_m42", "22991855"),
    "Z42": (r2 / "soc_z_m42", "23008975_0"),
    "X48": (r2 / "soc_x_m48", "23008975_1"),
    "Z48": (r2 / "soc_z_m48", "23008975_2"),
}

def require(ok, msg):
    if not ok:
        raise SystemExit(msg)

def last(pattern, text):
    matches = re.findall(pattern, text)
    require(bool(matches), "Missing output field: " + pattern)
    return matches[-1]

energies = {}
rows = []

for name, (d, job) in cases.items():

    text = (d / "OUTCAR").read_text(errors="replace")

    require("EDIFF is reached" in text, name + " unconverged")
    require("General timing" in text, name + " incomplete")

    pos = (d / "POSCAR").read_text().splitlines()

    species = pos[5].split()
    counts = list(map(int, pos[6].split()))
    nmn = counts[species.index("Mn")]

    require(nmn == 1, "Unexpected Mn count")

    f = Decimal(last(
        r"free\s+energy\s+TOTEN\s*=\s*([-\d.E+]+)", text
    ))

    e0 = Decimal(last(
        r"energy\(sigma->0\)\s*=\s*([-\d.E+]+)", text
    ))

    nk = int(last(r"NKPTS\s*=\s*(\d+)", text))
    nb = int(last(r"NBANDS\s*=\s*(\d+)", text))

    mesh = int(name[1:])

    require(nk == mesh**2, name + " incorrect NKPTS")
    require(nb == 48, name + " incorrect NBANDS")

    axis = last(
        r"SAXIS\s*=\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)",
        text
    )

    axis = tuple(map(float, axis))

    expected = (
        (1.0, 0.0, 0.0)
        if name.startswith("X")
        else (0.0, 0.0, 1.0)
    )

    require(axis == expected, name + " incorrect SAXIS")

    energies[name] = (f, e0)

    rows.append([
        name, job, mesh, nk, nb, nmn, f, e0
    ])

with (out / "energies.csv").open("w", newline="") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow([
        "case", "job_id", "mesh",
        "nkpts", "nbands", "n_mn",
        "F_eV", "E0_eV"
    ])
    w.writerows(rows)

maes = {}

with (out / "mae_convergence.csv").open("w", newline="") as f:

    w = csv.writer(f, lineterminator="\n")

    w.writerow([
        "mesh", "MAE_F_meV_per_Mn",
        "MAE_E0_meV_per_Mn",
        "absolute_difference_meV_per_Mn"
    ])

    for mesh in (42, 48):

        fx, ex = energies[f"X{mesh}"]
        fz, ez = energies[f"Z{mesh}"]

        mf = (fx-fz)*1000/nmn
        me = (ex-ez)*1000/nmn

        maes[mesh] = (mf, me)

        w.writerow([mesh, mf, me, abs(mf-me)])

        print(mesh, "MAE(F):", mf, "MAE(E0):", me)

print("42 to 48 F sensitivity:",
      abs(maes[48][0]-maes[42][0]))

print("42 to 48 E0 sensitivity:",
      abs(maes[48][1]-maes[42][1]))
