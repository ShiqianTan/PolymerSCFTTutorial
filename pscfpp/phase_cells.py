"""Spherical, cylindrical and planar reflecting cells at fixed AB loading."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import csv
import numpy as np
if __package__:
    from .cell import solve, DIM
    from .cmc import save
else:
    from cell import solve, DIM
    from cmc import save


def initial_size(g,f,c):
    scale={"S":1.12,"C":1.07,"L":1.58}[g]
    exponent={"S":.41,"C":.33,"L":.04}[g]
    return scale*(.70/c)**(1/DIM[g])*(f/.125)**exponent


def optimize(folder, f,c,g,factor=1):
    # Keep a fixed point count during size optimization to get smooth curves.
    r0=initial_size(g,f,c)
    intervals=round(r0/.019)*factor
    ds=.0025/factor
    path=folder/f"m{factor}_{f:.3f}_{c:.3f}_{g}"
    if (path/"opt.csv").is_file():
        return
    parent=None
    if factor>1:
        coarse=folder/f"m{factor//2}_{f:.3f}_{c:.3f}_{g}"
        best=next(csv.DictReader((coarse/"opt.csv").read_text().splitlines()))
        r0=float(best["R"])
        parent=np.loadtxt(coarse/f"{int(best['step']):02d}"/"w",skiprows=2)[:,1:]
    trials=[]
    states=[]
    def attempt(r):
        wd=path/f"{len(trials):02d}"
        core=r*(c*f)**(1/DIM[g])
        starts=[core]
        if not states and parent is not None:
            starts.insert(0,(r,parent))
        if states:
            closest=min(states,key=lambda t:abs(t[0]-r))
            starts.insert(0,(r,closest[1]))
        for j,init in enumerate(starts+[core*.96,core*1.04]):
            try:
                row,w=solve(wd,g,f,c,r,r/intervals,ds,init,tol=1e-7,ref=False)
                break
            except (RuntimeError,ValueError):
                if j==len(starts)+1:
                    raise
        row.update(step=len(trials),seed_id=j)
        trials.append(row)
        states.append((r,w))
        save(path/"curve.csv",trials)
    attempt(r0)
    spread=1.14 if factor==1 else 1.025
    attempt(r0/spread)
    attempt(r0*spread)
    for _ in range(6):
        curve=sorted(trials,key=lambda a:a["R"])
        idx=np.argmin([a["F"] for a in curve])
        if idx==0:
            attempt(curve[0]["R"]/1.14)
        elif idx==len(curve)-1:
            attempt(curve[-1]["R"]*1.14)
        else:
            break
    else:
        raise ValueError("unbracketed")
    for _ in range(3):
        curve=sorted(trials,key=lambda a:a["R"])
        idx=np.argmin([a["F"] for a in curve])
        low,best,high=curve[idx-1:idx+2]
        a,b,_=np.polyfit([p["R"] for p in (low,best,high)],
                         [p["F"] for p in (low,best,high)],2)
        r=-b/(2*a)
        if abs(r-best["R"])<.0002*r:
            break
        if not low["R"]<r<high["R"]:
            raise ValueError("invalid parabola")
        attempt(r)
    best=min(trials,key=lambda p:p["F"])
    save(path/"opt.csv",[best])


def batch(folder,jobs,tests):
    def run(t):
        try:
            optimize(folder,*t)
            return True
        except (RuntimeError,ValueError) as exc:
            print("incomplete",t,str(exc)[:110],flush=True)
            return False
    with ThreadPoolExecutor(jobs) as pool:
        flags=list(pool.map(run,tests))
    print("complete",sum(flags),"of",len(flags),flush=True)
    if not all(flags):
        raise SystemExit("Unresolved cell(s). Inspect the logs before ranking.")


def grid():
    return [(n/1000,c,g,1) for c in (.25,.4,.55,.7,.85,.95)
            for n in range(125,526,25) for g in "SCL"]


def edges(folder):
    """Refine both sides and both competing shapes of every observed transition."""
    result=[]
    for c in sorted({t[1] for t in grid()}):
        prev=None
        for f in sorted({t[0] for t in grid()}):
            def energy(g):
                path=folder/f"m2_{f:.3f}_{c:.3f}_{g}"/"opt.csv"
                return float(next(csv.DictReader(path.read_text().splitlines()))["F"])
            winner=min("SCL",key=energy)
            if prev and winner!=prev:
                result.extend((x,c,g,4) for x in (old_f,f) for g in (prev,winner))
            old_f,prev=f,winner
    return result


def infill(folder):
    """Fill the m=2 sign-change brackets in increments of 0.005."""
    border=edges(folder)
    jobs=[]
    for i in range(0,len(border),4):
        f,c,g,_=border[i]
        other=border[i+1][2]
        jobs.extend((round(f+j*.005,3),c,shape,m) for j in range(1,5)
                    for shape in (g,other) for m in (1,2))
    return jobs


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out",type=Path,default=Path("output/cells"))
    ap.add_argument("--jobs",type=int,default=4)
    ap.add_argument("--quick",action="store_true")
    ap.add_argument("--fine",action="store_true")
    ap.add_argument("--edges",action="store_true")
    args=ap.parse_args()
    if args.edges and args.quick:
        ap.error("--edges requires a full grid")
    cases=[(.3,.7,g,1) for g in "SCL"] if args.quick else grid()
    batch(args.out,args.jobs,cases)
    if args.fine or args.edges:
        batch(args.out,args.jobs,[(f,c,g,2) for f,c,g,_ in cases])
    if args.edges:
        batch(args.out,args.jobs,edges(args.out))
        extra=infill(args.out)
        for m in (1,2):
            batch(args.out,args.jobs,[t for t in extra if t[3]==m])
