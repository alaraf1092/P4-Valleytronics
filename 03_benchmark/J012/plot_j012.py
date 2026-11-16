from pathlib import Path
import csv

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parent
csvfile = root / "J012_stacking_distance.csv"
outdir = root / "figures"
outdir.mkdir(exist_ok=True)

with csvfile.open(newline="") as f:
    rows = list(csv.DictReader(f))

assert len(rows) == 4, "Expected four J008-J011 results"

groups = {"SeH_MnTe": [], "SeW_MnTe": []}

for r in rows:
    groups[r["stacking"]].append(r)

for stacking in groups:
    assert len(groups[stacking]) == 2
    groups[stacking].sort(key=lambda r: float(r["actual_d_A"]))

plt.rcParams.update({
    "font.size": 11,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "figure.dpi": 120,
    "savefig.dpi": 350,
})

figures = [
    ("dVB_meV", "Valence-like valley splitting",
     "Signed ΔVB (meV)", "J012_valence_splitting"),
    ("dCB_meV", "Conduction-like valley splitting",
     "Signed ΔCB (meV)", "J012_conduction_splitting"),
    ("m_W_z", "Induced W magnetic moment",
     "|mW,z| (μB)", "J012_W_moment"),
]

for key, title, ylabel, filename in figures:
    fig, ax = plt.subplots(figsize=(6.4, 4.5))

    for stacking, records in groups.items():
        x = [float(r["actual_d_A"]) for r in records]
        y = [float(r[key]) for r in records]

        if key == "m_W_z":
            y = [abs(value) for value in y]

        ax.plot(x, y, marker="o", linewidth=2,
                markersize=7, label=stacking)

        for xi, yi in zip(x, y):
            ax.annotate(
                f"{yi:.3f}" if key == "m_W_z" else f"{yi:+.2f}",
                (xi, yi),
                xytext=(0, 9),
                textcoords="offset points",
                ha="center",
                fontsize=9,
            )

    ax.set_title(title)
    ax.set_xlabel("Facing-layer separation (Å)")
    ax.set_ylabel(ylabel)
    ax.set_xlim(2.94, 3.17)
    ax.grid(alpha=0.25)
    ax.legend(frameon=False, loc="best")

    fig.tight_layout()

    for ext in ("png", "pdf"):
        path = outdir / f"{filename}.{ext}"
        fig.savefig(path, bbox_inches="tight")
        print("Created:", path)

    plt.close(fig)

print("\nAll J012 figures generated successfully.")
