from pathlib import Path
import csv
import re
import math
import statistics
import sys
import itertools

src=Path(sys.argv[1])
out=Path(sys.argv[2])

def require(condition,message):
    if not condition:
        raise RuntimeError(message)

def write_csv(name,header,rows):
    with (out/name).open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

def last(pattern,text):
    matches=re.findall(pattern,text)
    require(bool(matches),"Missing field: "+pattern)
    return matches[-1]

def mesh_key(k):
    key=tuple(round(x*48)%48 for x in k)

    for x,n in zip(k,key):
        diff=x-n/48
        diff-=round(diff)
        require(abs(diff)<1e-5,
                "Unexpected k-point grid")

    return key

def read_eigenval(path):

    lines=path.read_text().splitlines()

    ne,nk,nb=map(int,lines[5].split()[:3])

    require(ne==25,"Unexpected electron count")
    require(nk==2304,"Unexpected NKPTS")
    require(nb==48,"Unexpected NBANDS")

    states={}
    i=6

    for ik in range(1,nk+1):

        while i<len(lines) and not lines[i].strip():
            i+=1

        p=lines[i].split()
        i+=1

        k=tuple(map(float,p[:3]))
        weight=float(p[3])

        key=mesh_key(k)

        require(key not in states,
                "Duplicate k-point")

        energies=[]
        occupations=[]

        for band in range(1,nb+1):

            p=lines[i].split()
            i+=1

            require(int(p[0])==band,
                    "Band index mismatch")

            energies.append(float(p[1]))
            occupations.append(float(p[2]))

        states[key]={
            "index":ik,
            "k":k,
            "energy":energies,
            "occupation":occupations,
            "weight":weight
        }

    require(len(states)==2304,
            "Incomplete mesh")

    require(
        abs(sum(s["weight"] for s in states.values())-1)<1e-3,
        "Unexpected k-point weights"
    )

    return states

def percentile(values,p):

    values=sorted(values)

    if not values:
        return None

    x=(len(values)-1)*p
    lo=int(math.floor(x))
    hi=int(math.ceil(x))

    return values[lo]+(values[hi]-values[lo])*(x-lo)

def read_procar(path,target_indices):

    records={}
    ik=None
    band=None
    energy=None

    with path.open(errors="replace") as f:

        it=iter(f)

        for line in it:

            m=re.match(r"^\s*k-point\s+(\d+)\s*:",line)

            if m:
                ik=int(m.group(1))
                band=None
                continue

            m=re.match(
                r"^\s*band\s+(\d+).*?energy\s+([-\d.Ee+]+)",
                line
            )

            if m:
                band=int(m.group(1))
                energy=float(m.group(2))
                continue

            if ik not in target_indices:
                continue

            if band not in (24,25,26,27,28):
                continue

            if not line.strip().startswith("ion"):
                continue

            key=(ik,band)

            # For noncollinear PROCAR, the first projection
            # block is charge. Later blocks are spin components.
            if key in records:
                continue

            headers=line.split()[1:]

            if "tot" not in headers:
                continue

            ions={}

            for row in it:

                parts=row.split()

                if not parts:
                    continue

                if parts[0]=="tot":
                    break

                if not parts[0].isdigit():
                    raise RuntimeError(
                        "Unexpected PROCAR row: "+row
                    )

                ion=int(parts[0])

                values=list(map(float,parts[1:]))

                require(len(values)==len(headers),
                        "PROCAR column mismatch")

                ions[ion]=dict(zip(headers,values))

            require(set(ions)=={1,2,3},
                    "Unexpected PROCAR ion count")

            records[key]=(energy,ions)

    return records

def orbital_sum(ion,prefix):
    return sum(
        v for k,v in ion.items()
        if k.lower().startswith(prefix)
        and k.lower()!="tot"
    )

summary=[]
valley_rows=[]
separation_rows=[]
orbital_rows=[]
report=[]

targets={
    "K":(16,16,0),
    "Kprime":(32,32,0)
}

for axis in ["x","z"]:

    print("\n==========",axis.upper(),"==========",
          flush=True)

    d=src/f"scf_soc_{axis}_m48"

    text=(d/"OUTCAR").read_text(errors="replace")

    ef=float(last(r"E-fermi\s*:\s*([-\d.]+)",text))

    states=read_eigenval(d/"EIGENVAL")

    print("Fermi energy:",ef)
    print("K-points:",len(states))

    inversion=[]
    all_diff=[]
    near_diff=[]
    band_diff={i:[] for i in range(1,49)}

    pairs=0
    self_pairs=0

    for key,s in states.items():

        opposite=tuple((-v)%48 for v in key)

        require(opposite in states,
                "Missing inversion partner")

        if key>opposite:
            continue

        t=states[opposite]

        pairs+=1

        if key==opposite:
            self_pairs+=1

        for j in range(48):

            e1=s["energy"][j]
            e2=t["energy"][j]

            delta=(e1-e2)*1000
            absolute=abs(delta)

            near=min(abs(e1-ef),abs(e2-ef))<=1.0

            inversion.append([
                s["index"],t["index"],j+1,
                *s["k"],*t["k"],
                e1,e2,delta,absolute,
                int(near),int(key==opposite)
            ])

            if key!=opposite:

                all_diff.append(absolute)
                band_diff[j+1].append(absolute)

                if near:
                    near_diff.append(absolute)

    require(pairs==1154,
            "Unexpected inversion-pair count")

    require(self_pairs==4,
            "Unexpected self-inverse point count")

    require(bool(near_diff),
            "No near-Fermi states found")

    write_csv(
        f"inversion_{axis}.csv",
        [
            "k_index","minus_k_index","band",
            "kx","ky","kz",
            "minus_kx","minus_ky","minus_kz",
            "energy_eV","partner_eV",
            "delta_meV","abs_delta_meV",
            "within_1eV_EF","self_inverse"
        ],
        inversion
    )

    stats=[
        axis,pairs,self_pairs,
        len(all_diff),len(near_diff),
        max(all_diff),
        statistics.mean(all_diff),
        percentile(all_diff,0.95),
        max(near_diff),
        statistics.mean(near_diff),
        percentile(near_diff,0.95)
    ]

    summary.append(stats)

    print("Unique inversion pairs:",pairs)
    print("Self-inverse k-points:",self_pairs)
    print("Maximum mismatch (meV):",max(all_diff))
    print("Near-EF maximum (meV):",max(near_diff))
    print("Near-EF mean (meV):",statistics.mean(near_diff))
    print("Near-EF P95 (meV):",percentile(near_diff,0.95))

    report.append(
        f"{axis.upper()} near-EF maximum mismatch: "
        f"{max(near_diff):.8f} meV"
    )

    write_csv(
        f"inversion_by_band_{axis}.csv",
        ["band","maximum_meV","mean_meV","p95_meV"],
        [
            [
                band,max(v),
                statistics.mean(v),
                percentile(v,0.95)
            ]
            for band,v in band_diff.items()
        ]
    )

    valleys={}

    for label,key in targets.items():

        require(key in states,"Missing valley")

        valleys[label]=states[key]

        print(label,"index:",states[key]["index"])
        print(label,"coordinates:",states[key]["k"])

    a=valleys["K"]
    b=valleys["Kprime"]

    print("\nBand 24-28 valley comparison")

    for j in range(48):

        ea=a["energy"][j]
        eb=b["energy"][j]

        diff=(ea-eb)*1000

        valley_rows.append([
            axis,j+1,
            ea,eb,ea-ef,eb-ef,
            diff,
            a["occupation"][j],
            b["occupation"][j]
        ])

        if 24<=j+1<=28:
            print(
                f"Band {j+1}: "
                f"K-EF={ea-ef:+.8f} "
                f"Kprime-EF={eb-ef:+.8f} "
                f"delta={diff:+.8f} meV"
            )

    for label,v in valleys.items():

        gap=(v["energy"][26]-v["energy"][25])*1000

        separation_rows.append([
            axis,label,
            v["energy"][25]-ef,
            v["energy"][26]-ef,
            gap
        ])

        print(f"{label} band 26-27 separation: {gap:.8f} meV")

        report.append(
            f"{axis.upper()} {label} bands 26-27 separation: "
            f"{gap:.8f} meV"
        )

    print("\nReading orbital projections...",flush=True)

    indices={v["index"] for v in valleys.values()}

    projections=read_procar(d/"PROCAR",indices)

    for label,v in valleys.items():

        ik=v["index"]

        for band in (24,25,26,27,28):

            key=(ik,band)

            require(
                key in projections,
                f"Missing PROCAR block {key}"
            )

            pro_energy,ions=projections[key]

            eigen=v["energy"][band-1]

            require(
                abs(pro_energy-eigen)<0.001,
                "PROCAR/EIGENVAL mismatch"
            )

            mn_d=orbital_sum(ions[1],"d")

            se_p=(
                orbital_sum(ions[2],"p")+
                orbital_sum(ions[3],"p")
            )

            total=sum(
                ions[i]["tot"] for i in (1,2,3)
            )

            require(total>0,
                    "Invalid projected weight")

            mn_fraction=100*mn_d/total
            se_fraction=100*se_p/total

            orbital_rows.append([
                axis,label,ik,band,eigen-ef,
                mn_d,se_p,total,
                mn_fraction,se_fraction
            ])

            print(
                f"{axis.upper()} {label} band {band}: "
                f"Mn-d={mn_fraction:.2f}% "
                f"Se-p={se_fraction:.2f}% "
                f"projected={total:.4f}"
            )

write_csv(
    "inversion_summary.csv",
    [
        "axis","unique_pairs","self_inverse",
        "all_comparisons","near_EF_comparisons",
        "max_all_meV","mean_all_meV","p95_all_meV",
        "max_near_EF_meV","mean_near_EF_meV",
        "p95_near_EF_meV"
    ],
    summary
)

write_csv(
    "valley_energies.csv",
    [
        "axis","band","K_eV","Kprime_eV",
        "K_minus_EF_eV","Kprime_minus_EF_eV",
        "delta_meV","occupation_K","occupation_Kprime"
    ],
    valley_rows
)

write_csv(
    "band_separation.csv",
    [
        "axis","valley","band26_minus_EF_eV",
        "band27_minus_EF_eV","separation_meV"
    ],
    separation_rows
)

write_csv(
    "valley_orbitals.csv",
    [
        "axis","valley","k_index","band",
        "energy_minus_EF_eV",
        "Mn_d_weight","Se_p_weight",
        "total_projected_weight",
        "Mn_d_percent_projected",
        "Se_p_percent_projected"
    ],
    orbital_rows
)

report.extend([
    "",
    "Methodological notes",
    "Inversion comparison uses energy-ordered bands.",
    "Self-inverse k-points excluded from mismatch statistics.",
    "Near-EF window is plus or minus 1 eV.",
    "Orbital percentages use summed projected charge.",
    "Individual nearly degenerate bands may mix.",
    "Band 26-27 separation is distinct from valley splitting.",
    "Physical orbital correspondence requires further review.",
    "No spontaneous valley polarization claim is made."
])

(out/"J025_REPORT.txt").write_text(
    "\n".join(report)+"\n"
)

print("\nJ025 ANALYSIS COMPLETE")
