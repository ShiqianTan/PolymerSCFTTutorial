"""Locate zero excess grand potential on a single-core branch, AB/B, f=.125."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import traceback
import numpy as np
if __package__:
    from .cell import solve,seed,DIM
else:
    from cell import solve,seed,DIM


def save(path, rows):
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def tag(setting):
    g,R,h,ds,tol=setting
    return f"{g}_R{R}_h{h}_s{ds}_e{tol}"


def search(folder, setting):
    g,R,h,ds,tol=setting
    path=folder/tag(setting)
    path.mkdir(parents=True,exist_ok=True)
    base,add,width={"S":(.00470,.01265,.00145),"C":(.0052,.047,.006),
                    "L":(.012,.261,.047)}[g]
    scale=(4/R)**DIM[g]
    mid=base+add*scale
    if g=="S" and R==6:
        mid,width=.00857,.00055
    if (h==.0025 and ds==.000625) or (h==.005 and ds==.0003125):
        mid,width=.017744,.00008
    trials=[]
    states=[]
    def point(c):
        if states:
            first=(R, min(states,key=lambda z:abs(z[0]-c))[1])
        else:
            first=(4,seed(g)) if g!="L" else c*.125*R
            if g=="S" and h==.005 and R in (3,5):
                old=(g,R,.01,ds,tol)
                parent=folder/tag(old)
                first=(R,np.loadtxt(parent/"00"/"w",skiprows=2)[:,1:])
            if h==.0025 or R==6 or (h==.005 and ds==.0003125):
                old=(g,5,.01,ds,tol) if R==6 else (g,4,.005,ds,tol)
                if ds==.0003125:
                    old=(g,4,.005,.000625,tol)
                parent=folder/tag(old)
                k=int(next(csv.DictReader((parent/"root.csv").read_text().splitlines()))["step"])
                first=(old[1],np.loadtxt(parent/f"{k:02d}"/"w",skiprows=2)[:,1:])
        wd=path/f"{len(trials):02d}"
        row,w=solve(wd,g,.125,c,R,h,ds,first,tol)
        row.update(step=len(trials))
        states.append((c,w))
        trials.append(row)
        save(path/"steps.csv",trials)
        print(path.name,len(trials),round(c,10),row["bulk"],row["omega"],flush=True)
        return row

    a=point(mid-width*scale)
    b=point(mid+width*scale)
    if not a["omega"]>0>b["omega"]:
        raise ValueError(("no bracket",a["omega"],b["omega"]))
    prev,last=a,b
    for _ in range(12):
        t=last["omega"]/(last["omega"]-prev["omega"])
        c=last["c"]+t*(prev["c"]-last["c"])
        if not a["c"]<c<b["c"]:
            c=(a["c"]+b["c"])/2
        prev,last=last,point(c)
        if abs(last["omega"])<1e-6:
            save(path/"root.csv",[dict(last,lo=a["c"],hi=b["c"],olo=a["omega"],ohi=b["omega"])])
            return
        if last["omega"]>0:
            a=last
        else:
            b=last
    raise ValueError("root not converged")


def settings():
    tests=[("S",4,h,s,1e-8) for s in (.0025,.00125,.000625)
           for h in (.02,.01,.005)]
    tests += [("S",4,.01,.005,1e-8),("S",4,.01,.0003125,1e-8),
              ("S",4,.0025,.00125,1e-8),("S",4,.01,.00125,1e-9)]
    tests += [("S",r,.01,s,1e-8) for r in (3,5,6) for s in (.00125,.000625)]
    tests += [(g,4,.01,s,1e-8) for g in "CL" for s in (.0025,.00125,.000625)]
    tests += [(g,r,h,s,1e-8) for g in "CL" for r,h in [(4,.005),(5,.01)]
              for s in (.00125,.000625)]
    tests += [("S",4,.005,.0003125,1e-8),("S",4,.0025,.000625,1e-8)]
    tests += [("S",r,.005,s,1e-8) for r in (3,5) for s in (.00125,.000625)]
    tests += [(g,3,.01,s,1e-8) for g in "CL" for s in (.00125,.000625)]
    return tests


def batch(dest,jobs,tests):
    def task(setting):
        path=dest/tag(setting)
        if (path/"root.csv").exists():
            return True
        try:
            search(dest,setting)
            return True
        except Exception:
            print("FAILED",path,traceback.format_exc(),flush=True)
            return False
    with ThreadPoolExecutor(jobs) as workers:
        results=list(workers.map(task,tests))
    if not all(results):
        raise SystemExit(f"{results.count(False)} incomplete roots")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,default=Path("output/cmc"))
    ap.add_argument("--jobs",type=int,default=4)
    ap.add_argument("--quick",action="store_true")
    args=ap.parse_args()
    tests=settings()[:1] if args.quick else settings()
    special=[t for t in tests if (t[0]=="S" and t[2]==.005 and t[1] in (3,5)) or t[1]==6 or t[2]==.0025 or (t[2]==.005 and t[3]==.0003125)]
    batch(args.out,args.jobs,[t for t in tests if t not in special])
    batch(args.out,args.jobs,special)
