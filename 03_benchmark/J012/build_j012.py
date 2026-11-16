from pathlib import Path
import csv

root = Path(__file__).resolve().parent.parent
outdir = root / "J012"

runs = [
    ("J008", "SeH_MnTe", "2.975",
     "J008/j008/SeH_MnTe_UW2p87_Mn3p99_k18/j004_summary.csv"),
    ("J011", "SeH_MnTe", "3.130",
     "J011/j011/SeH_MnTe_d3p130_UW2p87_Mn3p99_k18/j004_summary.csv"),
    ("J010", "SeW_MnTe", "2.975",
     "J010/j010/SeW_MnTe_d2p975_UW2p87_Mn3p99_k18/j004_summary.csv"),
    ("J009", "SeW_MnTe", "3.130",
     "J009/j009/SeW_MnTe_UW2p87_Mn3p99_k18/j004_summary.csv"),
]

data = []

for job, stacking, target, filename in runs:
    path = root / filename

    # Support both full Anvil runs and lightweight GitHub copies.
    if not path.is_file():
        path = root / job / "j004_summary.csv"

    if not path.is_file():
        raise FileNotFoundError(
            f"{job}: source summary CSV not found: {path}"
        )

    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))

    if len(rows) != 1:
        raise RuntimeError(f"{job}: expected exactly one result")

    r = rows[0]

    if r["kmesh"] != "18x18x1":
        raise RuntimeError(f"{job}: unexpected kmesh")

    if r["warnings"].strip():
        raise RuntimeError(f"{job}: parser warnings: {r['warnings']}")

    d = float(r["d_A"])

    if abs(d - float(target)) > 0.001:
        raise RuntimeError(f"{job}: distance mismatch: {d}")

    for kind in ("VB", "CB"):
        delta = (
            float(r[f"E_{kind}_K"])
            - float(r[f"E_{kind}_Kp"])
        ) * 1000

        if abs(delta - float(r[f"d{kind}_meV"])) > 0.15:
            raise RuntimeError(f"{job}: {kind} splitting mismatch")

    data.append({
        "job": job,
        "stacking": stacking,
        "target_d_A": target,
        "actual_d_A": r["d_A"],
        "dVB_meV": r["dVB_meV"],
        "dCB_meV": r["dCB_meV"],
        "dKKp_meV": r["dKKp_meV"],
        "m_W_z": r["m_W_z"],
        "m_Mn_z": r["m_Mn_z"],
        "soc_minority_eV": r["soc_minority_eV"],
        "VBmin_minus_EF": r["VBmin_minus_EF"],
        "E_eV": r["E_eV"],
        "nbands": r["nbands"],
        "nelect": r["nelect"],
        "encut": r["encut"],
    })

fields = list(data[0])

csvfile = outdir / "J012_stacking_distance.csv"

with csvfile.open("w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields)
    writer.writeheader()
    writer.writerows(data)

matrix = {
    (r["stacking"], r["target_d_A"]): float(r["dVB_meV"])
    for r in data
}

seh = (
    matrix["SeH_MnTe", "3.130"]
    - matrix["SeH_MnTe", "2.975"]
)

sew = (
    matrix["SeW_MnTe", "3.130"]
    - matrix["SeW_MnTe", "2.975"]
)

interaction = sew - seh

report = [
    "# J012: Stacking–distance SOC analysis",
    "",
    "All values are extracted from the original parser CSV files.",
    "",
    "| Job | Stacking | d (Å) | ΔVB (meV) | ΔCB (meV) | mW (μB) |",
    "|---|---|---:|---:|---:|---:|",
]

for r in data:
    report.append(
        f'| {r["job"]} | {r["stacking"]} | '
        f'{float(r["actual_d_A"]):.4f} | '
        f'{float(r["dVB_meV"]):+.2f} | '
        f'{float(r["dCB_meV"]):+.2f} | '
        f'{float(r["m_W_z"]):+.3f} |'
    )

report += [
    "",
    "## Distance response",
    "",
    f"- SeH_MnTe: {seh:+.2f} meV",
    f"- SeW_MnTe: {sew:+.2f} meV",
    f"- Difference in responses: {interaction:+.2f} meV",
    "",
    "## Interpretation limits",
    "",
    "- Fixed-geometry, self-consistent SOC calculations.",
    "- Each stacking originates from a separately relaxed structure.",
    "- Selected VB-like states lie above EF.",
    "- The distance-response interaction needs further convergence assessment.",
    "- No causal magnetic-proximity mechanism has been proven.",
    "- The published reference discrepancy remains unresolved.",
]

mdfile = outdir / "J012_results.md"
mdfile.write_text("\n".join(report) + "\n")

print("\n===== VERIFIED J012 RESULTS =====")
for r in data:
    print(
        f'{r["job"]}: {r["stacking"]:<10} '
        f'd={float(r["actual_d_A"]):.4f} A '
        f'dVB={float(r["dVB_meV"]):+.2f} meV '
        f'dCB={float(r["dCB_meV"]):+.2f} meV'
    )

print(f"\nSeH distance response: {seh:+.2f} meV")
print(f"SeW distance response: {sew:+.2f} meV")
print(f"Difference in responses: {interaction:+.2f} meV")
print("\nWritten:", csvfile)
print("Written:", mdfile)
