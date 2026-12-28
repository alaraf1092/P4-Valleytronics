from pathlib import Path
import sys
import csv
import re

src=Path(sys.argv[1])
out=Path(sys.argv[2])

out.mkdir(parents=True,exist_ok=True)

def require(ok,msg):
    if not ok:
        raise RuntimeError(msg)

def write(name,header,rows):
    with (out/name).open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

def ratio(a,b):
    if abs(a+b)<1e-10:
        return None
    return (a-b)/(a+b)

def read_procar(path,targets):

    records={}
    ik=None
    band=None

    with path.open(errors="replace") as f:

        it=iter(f)

        for line in it:

            m=re.match(
                r"^\s*k-point\s+(\d+)\s*:",line
            )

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

            if ik not in targets:
                continue

            if band not in range(24,29):
                continue

            if not line.strip().startswith("ion"):
                continue

            key=(ik,band)

            if key in records:
                continue

            headers=line.split()[1:]

            if "tot" not in headers:
                continue

            blocks=[]
            current={}

            for row in it:

                p=row.split()

                if not p or p[0]=="ion":
                    continue

                if p[0]=="tot":

                    require(set(current)=={1,2,3},
                            "Unexpected ion count")

                    blocks.append(current)
                    current={}

                    if len(blocks)==4:
                        break

                    continue

                require(p[0].isdigit(),
                        "Unexpected PROCAR format")

                values=list(map(float,p[1:]))

                require(len(values)==len(headers),
                        "PROCAR column mismatch")

                current[int(p[0])]=dict(
                    zip(headers,values)
                )

            require(len(blocks)==4,
                    "Missing spin component")

            records[key]=(energy,blocks)

    require(len(records)==10,
            "Missing projected states")

    return records

orbital=[]
extrema=[]
local=[]
combined=[]
exchange=[]

for axis in ["x","z"]:

    d=src/f"scf_soc_{axis}_m48"

    text=(d/"OUTCAR").read_text(errors="replace")

    ef=float(re.findall(
        r"E-fermi\s*:\s*([-\d.]+)",text
    )[-1])

    pos=(d/"POSCAR").read_text().splitlines()

    require(pos[5].split()==["Mn","Se"],
            "Species mismatch")

    require(pos[6].split()==["1","2"],
            "Composition mismatch")

    require(pos[7].strip().lower().startswith("d"),
            "Direct coordinates required")

    require(float(pos[9].split()[2])>
            float(pos[10].split()[2]),
            "Sublayer order mismatch")

    lines=(d/"EIGENVAL").read_text().splitlines()

    ne,nk,nb=map(int,lines[5].split()[:3])

    require((ne,nk,nb)==(25,2304,48),
            "Unexpected EIGENVAL dimensions")

    states={}
    i=6

    for ik in range(1,nk+1):

        while not lines[i].strip():
            i+=1

        k=tuple(map(float,lines[i].split()[:3]))
        i+=1

        key=tuple(round(v*48)%48 for v in k)

        require(key not in states,
                "Duplicate k-point")

        energies=[]

        for j in range(nb):

            p=lines[i].split()
            i+=1

            require(int(p[0])==j+1,
                    "Band mismatch")

            energies.append(float(p[1]))

        states[key]=(ik,k,energies)

    require(len(states)==2304,
            "Incomplete mesh")

    valleys={
        "K":(16,16,0),
        "Kprime":(32,32,0)
    }

    targets={
        states[key][0] for key in valleys.values()
    }

    require(targets=={785,1569},
            "Valley index mismatch")

    records=read_procar(d/"PROCAR",targets)

    for band in range(22,31):

        j=band-1

        lo=min(states.values(),
               key=lambda s:s[2][j])

        hi=max(states.values(),
               key=lambda s:s[2][j])

        emin=lo[2][j]-ef
        emax=hi[2][j]-ef

        extrema.append([
            axis,band,emin,emax,
            *lo[1],*hi[1],
            int(emin<=0<=emax)
        ])

    offsets=[
        (1,0),(-1,0),(0,1),(0,-1),
        (1,-1),(-1,1)
    ]

    summary={}

    for label,key in valleys.items():

        ik,k,energies=states[key]

        for band in range(24,29):

            center=energies[band-1]

            diffs=[]

            for dx,dy in offsets:

                neighbor=(
                    (key[0]+dx)%48,
                    (key[1]+dy)%48,
                    0
                )

                neighbor_e=states[neighbor][2][band-1]

                diffs.append(
                    (neighbor_e-center)*1000
                )

            if min(diffs)>0.005:
                kind="LOCAL_MINIMUM"
            elif max(diffs)<-0.005:
                kind="LOCAL_MAXIMUM"
            elif min(diffs)<-0.005 and max(diffs)>0.005:
                kind="MIXED_CURVATURE"
            else:
                kind="NEAR_FLAT_OR_UNRESOLVED"

            local.append([
                axis,label,band,center-ef,
                kind,*diffs
            ])

            energy,blocks=records[(ik,band)]

            require(abs(energy-center)<0.001,
                    "PROCAR energy mismatch")

            charge=blocks[0]

            up=charge[2]
            low=charge[3]

            upz=up["pz"]
            lpz=low["pz"]

            ppz=ratio(upz,lpz)

            ptot=ratio(up["tot"],low["tot"])

            total=sum(charge[n]["tot"]
                      for n in (1,2,3))

            require(total>0,
                    "Invalid projection weight")

            spin=[
                sum(b[n]["tot"] for n in (1,2,3))
                for b in blocks[1:]
            ]

            cart=(
                (spin[2],spin[1],-spin[0])
                if axis=="x" else tuple(spin)
            )

            norm=[v/total for v in cart]

            orbital.append([
                axis,label,band,energy-ef,
                up["px"],up["py"],upz,
                low["px"],low["py"],lpz,
                up["tot"],low["tot"],
                ppz,ptot,*norm
            ])

            summary[(label,band)]=(
                energy,upz,lpz,ppz
            )

    for label in valleys:

        a=summary[(label,26)]
        b=summary[(label,27)]

        u=a[1]+b[1]
        l=a[2]+b[2]

        separation=(b[0]-a[0])*1000

        combined.append([
            axis,label,u,l,
            ratio(u,l),separation
        ])

        expected=0.439 if axis=="x" else 61.407

        require(abs(separation-expected)<0.001,
                "Band separation mismatch")

    for band in (26,27):

        a=summary[("K",band)]
        b=summary[("Kprime",band)]

        require(a[3] is not None and
                b[3] is not None,
                "Missing pz polarization")

        delta=(a[0]-b[0])*1000

        exchange.append([
            axis,band,delta,
            a[3],b[3],a[3]+b[3],
            a[1]-b[2],a[2]-b[1]
        ])

        require(abs(delta)<0.001,
                "Valley energy mismatch")

        require(abs(a[3]+b[3])<0.01,
                "Valley exchange mismatch")

        expected_pol=(
            0 if axis=="x"
            else (1 if band==26 else -1)
        )

        require(abs(a[3]-expected_pol)<0.01,
                "Unexpected polarization")

        print(
            axis,band,
            "P_K",a[3],
            "P_Kprime",b[3],
            "Delta_meV",delta
        )

write(
    "global_extrema.csv",
    ["axis","band","minimum_eV","maximum_eV",
     "min_kx","min_ky","min_kz",
     "max_kx","max_ky","max_kz","crosses_EF"],
    extrema
)

write(
    "local_extrema.csv",
    ["axis","valley","band","E_minus_EF_eV",
     "classification"]+
    [f"neighbor_{i}_meV" for i in range(1,7)],
    local
)

write(
    "sublayer_spin.csv",
    ["axis","valley","band","E_minus_EF_eV",
     "upper_px","upper_py","upper_pz",
     "lower_px","lower_py","lower_pz",
     "upper_total","lower_total",
     "P_pz","P_Se_total",
     "spin_x_normalized","spin_y_normalized",
     "spin_z_normalized"],
    orbital
)

write(
    "combined_subspace.csv",
    ["axis","valley","upper_pz","lower_pz",
     "combined_P_pz","separation_meV"],
    combined
)

write(
    "valley_exchange.csv",
    ["axis","band","delta_meV","P_K","P_Kprime",
     "P_sum","upper_lower_difference",
     "lower_upper_difference"],
    exchange
)

print("J025E/F REPRODUCTION PASSED")
