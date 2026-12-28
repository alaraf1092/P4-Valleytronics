from pathlib import Path
from decimal import Decimal as D
import sys
import re
import csv

root=Path(sys.argv[1])
out=Path(sys.argv[2])

out.mkdir(parents=True,exist_ok=True)

def require(condition,message):
    if not condition:
        raise SystemExit("ERROR: "+message)

def last(pattern,text):
    m=re.findall(pattern,text)
    require(bool(m),"Missing field "+pattern)
    return m[-1]

def write_csv(name,header,rows):
    with (out/name).open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

results={}
soc={}
rows=[]

for axis in ["x","z"]:

    case=f"scf_soc_{axis}_m48"
    d=root/case

    text=(d/"OUTCAR").read_text(errors="replace")
    osz=(d/"OSZICAR").read_text(errors="replace")

    require("EDIFF is reached" in text,
            case+" unconverged")

    require("General timing" in text,
            case+" incomplete")

    nk=int(last(r"NKPTS\s*=\s*(\d+)",text))
    nb=int(last(r"NBANDS\s*=\s*(\d+)",text))
    ic=int(last(r"ICHARG\s*=\s*(\d+)",text))

    require(nk==2304,"Incorrect k-point count")
    require(nb==48,"Incorrect NBANDS")
    require(ic==1,"Incorrect ICHARG")

    saxis=last(
        r"SAXIS\s*=\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)",
        text
    )

    saxis=tuple(map(float,saxis))

    expected=(1,0,0) if axis=="x" else (0,0,1)

    require(saxis==expected,"SAXIS mismatch")

    f=D(last(
        r"free\s+energy\s+TOTEN\s*=\s*([-\d.E+]+)",
        text
    ))

    e=D(last(
        r"energy\(sigma->0\)\s*=\s*([-\d.E+]+)",
        text
    ))

    ef=D(last(r"E-fermi\s*:\s*([-\d.]+)",text))

    m=last(
        r"mag=\s*([-\d.E+]+)\s+([-\d.E+]+)\s+([-\d.E+]+)",
        osz
    )

    m=tuple(map(D,m))

    require(
        abs(m[0])<D("0.001") and
        abs(m[1])<D("0.001") and m[2]>0,
        "Unexpected final spinor orientation"
    )

    if axis=="x":
        cart=(m[2],m[1],-m[0])
    else:
        cart=m

    ions=re.findall(
        r"Ion:\s*(\d+)\s+E_soc:\s*([-\d.E+]+)",
        text
    )

    require(len(ions)>=3,"Missing SOC energies")

    soc[axis]={
        int(i):D(v) for i,v in ions[-3:]
    }

    require(set(soc[axis])=={1,2,3},
            "Invalid SOC ion indices")

    steps=len(re.findall(
        r"^\s*(?:DAV|RMM|CG):",
        osz,re.M
    ))

    results[axis]=(f,e)

    rows.append([
        axis,nk,nb,ic,steps,
        f,e,ef,*cart
    ])

    print(case,"F",f,"E0",e)
    print("Cartesian moment:",cart)

write_csv(
    "scf_energies.csv",
    ["axis","nkpts","nbands","icharg",
     "iterations","F_eV","E0_eV","EF_eV",
     "Mx_muB","My_muB","Mz_muB"],
    rows
)

mf=(results["x"][0]-results["z"][0])*1000
me=(results["x"][1]-results["z"][1])*1000

require(mf==D("-0.45202"),"Unexpected MAE F")
require(me==D("-0.46237"),"Unexpected MAE E0")

fixed_f=D("-0.45147")
fixed_e=D("-0.46376")

df=abs(mf-fixed_f)
de=abs(me-fixed_e)

write_csv(
    "mae_comparison.csv",
    ["estimator","fixed_meV_per_Mn",
     "SCF_meV_per_Mn","abs_difference_meV_per_Mn"],
    [
        ["F",fixed_f,mf,df],
        ["E0",fixed_e,me,de]
    ]
)

soc_rows=[]

for ion,element in [(1,"Mn"),(2,"Se"),(3,"Se")]:

    x=soc["x"][ion]
    z=soc["z"][ion]
    delta=(x-z)*1000

    soc_rows.append([ion,element,x,z,delta])

write_csv(
    "onsite_soc_energy.csv",
    ["ion","element","X_eV","Z_eV","X_minus_Z_meV"],
    soc_rows
)

print("MAE F:",mf,"meV/Mn")
print("MAE E0:",me,"meV/Mn")
print("Fixed versus SCF F:",df)
print("Fixed versus SCF E0:",de)

require(df<=D("0.05"),"F agreement exceeded threshold")
require(de<=D("0.05"),"E0 agreement exceeded threshold")

print("J024A NUMERICAL VALIDATION PASSED")
