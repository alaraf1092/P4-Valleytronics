from pathlib import Path
from decimal import Decimal as D
import hashlib
import csv
import re
import sys

home = Path(sys.argv[1])
out22 = Path(sys.argv[2])
out23 = Path(sys.argv[3])

roots = {
    "30": "j018_mnse2_mae_mesh_corrected",
    "36": "j018_mnse2_mae_mesh_R2",
    "20": "j020_mnse2_mae_smearing",
    "R1": "j021_mnse2_mae_dense_mesh_R1",
    "R2": "j021_mnse2_mae_dense_mesh_R2",
    "23": "j023_mnse2_mae_cross_validation",
}

pairs = [
    ("J018",30,"0.02","30","30","soc_{}_m30"),
    ("J018",36,"0.02","36","36","soc_{}_m36"),
    ("J020",36,"0.01","20","20","soc_{}_s01"),
    ("J020",36,"0.05","20","20","soc_{}_s05"),
    ("J021",42,"0.02","R1","R2","soc_{}_m42"),
    ("J021",48,"0.02","R2","R2","soc_{}_m48"),
    ("J023",48,"0.01","23","23","soc_{}_m48_s01"),
    ("J023",54,"0.02","23","23","soc_{}_m54_s02"),
]

def require(ok,msg):
    if not ok:
        raise SystemExit("ERROR: "+msg)

def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1048576),b""):
            h.update(chunk)
    return h.hexdigest()

def last(pattern,text):
    matches=re.findall(pattern,text)
    require(bool(matches),"Missing "+pattern)
    return matches[-1]

def incar(p):
    data={}
    for line in p.read_text().splitlines():
        line=line.split("!")[0].split("#")[0]
        for part in line.split(";"):
            if "=" in part:
                k,v=part.split("=",1)
                data[k.strip().upper()]=" ".join(v.split())
    return data

reference = home/roots["R2"]/"soc_x_m48"

hashes = {
    f:digest(reference/f)
    for f in ["POSCAR","POTCAR","CHGCAR"]
}

pos=(reference/"POSCAR").read_text().splitlines()
nmn=int(pos[6].split()[pos[5].split().index("Mn")])

require(nmn==1,"Unexpected Mn count")

rows=[]
energies=[]
results={}

for stage,mesh,sigma,rx,rz,pattern in pairs:

    pair={}

    for axis,r in [("x",rx),("z",rz)]:

        d=home/roots[r]/pattern.format(axis)

        print("Checking:",d.name)

        for f,h in hashes.items():
            require(digest(d/f)==h,f"{d.name}: {f} mismatch")

        inc=incar(d/"INCAR")
        text=(d/"OUTCAR").read_text(errors="replace")

        require("EDIFF is reached" in text,"Unconverged")
        require("General timing" in text,"Incomplete")

        expected="1 0 0" if axis=="x" else "0 0 1"

        require(inc["SAXIS"]==expected,"SAXIS mismatch")
        require(inc["ICHARG"]=="11","ICHARG mismatch")
        require(D(inc["SIGMA"])==D(sigma),"SIGMA mismatch")
        require(inc["ISMEAR"]=="0","ISMEAR mismatch")
        require(inc["ISYM"]=="-1","ISYM mismatch")
        require(D(inc["ENCUT"])==500,"ENCUT mismatch")
        require(D(inc["EDIFF"])==D("1E-8"),"EDIFF mismatch")
        require(inc["MAGMOM"]=="0 0 5 0 0 0 0 0 0",
                "MAGMOM mismatch")

        nk=int(last(r"NKPTS\s*=\s*(\d+)",text))
        nb=int(last(r"NBANDS\s*=\s*(\d+)",text))

        require(nk==mesh*mesh,"NKPTS mismatch")
        require(nb==48,"NBANDS mismatch")

        f=D(last(
            r"free\s+energy\s+TOTEN\s*=\s*([-\d.E+]+)",
            text
        ))

        e=D(last(
            r"energy\(sigma->0\)\s*=\s*([-\d.E+]+)",
            text
        ))

        pair[axis]=(f,e)

        energies.append([
            stage,mesh,sigma,axis,nk,nb,f,e,
            digest(d/"OUTCAR")
        ])

    mf=(pair["x"][0]-pair["z"][0])*1000/nmn
    me=(pair["x"][1]-pair["z"][1])*1000/nmn

    results[(mesh,sigma)]=(mf,me)

    rows.append([stage,mesh,sigma,mf,me,abs(mf-me)])

    print(stage,mesh,sigma,mf,me)

def write_csv(p,header,data):
    with p.open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header)
        w.writerows(data)

header=[
    "stage","mesh","sigma_eV",
    "MAE_F_meV_per_Mn",
    "MAE_E0_meV_per_Mn",
    "estimator_difference_meV_per_Mn"
]

eheader=[
    "stage","mesh","sigma_eV","axis",
    "nkpts","nbands","F_eV","E0_eV",
    "OUTCAR_SHA256"
]

write_csv(out22/"controlled_mae.csv",header,rows)
write_csv(out22/"controlled_energies.csv",eheader,energies)

write_csv(
    out23/"mae_cross_validation.csv",
    header,
    [r for r in rows if r[0]=="J023"]
)

write_csv(
    out23/"energies.csv",
    eheader,
    [r for r in energies if r[0]=="J023"]
)

baseline=results[(48,"0.02")]
dense=results[(54,"0.02")]
smear=results[(48,"0.01")]

tests=[
    ("Mesh_F",abs(dense[0]-baseline[0]),D("0.03")),
    ("Mesh_E0",abs(dense[1]-baseline[1]),D("0.05")),
    ("Smearing_F",abs(smear[0]-baseline[0]),D("0.05")),
    ("Smearing_E0",abs(smear[1]-baseline[1]),D("0.05")),
]

validation=[]

for name,value,threshold in tests:

    status="PASS" if value<=threshold else "FAIL"

    validation.append([name,value,threshold,status])

    print(name,value,threshold,status)

    require(status=="PASS",name+" threshold exceeded")

write_csv(
    out23/"acceptance_tests.csv",
    ["test","observed_meV_per_Mn",
     "threshold_meV_per_Mn","status"],
    validation
)

require(
    dense==(D("-0.46445"),D("-0.48300")),
    "Unexpected 54 mesh results"
)

require(
    smear==(D("-0.46506"),D("-0.47291")),
    "Unexpected 48 mesh results"
)

print("ALL CONTROLLED RESULTS VERIFIED")
