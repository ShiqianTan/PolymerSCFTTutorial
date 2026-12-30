"""Gather PSCF++ cells and roots or replay the derived tables from CSV alone."""
import argparse
import csv
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
if __package__:
    from .cmc import settings, tag, save
    from .cell import ROOT, homogeneous, read
    from .phase_cells import grid, edges, infill
else:
    from cmc import settings, tag, save
    from cell import ROOT, homogeneous, read
    from phase_cells import grid, edges, infill


def load(path):
    with path.open() as stream:
        return [{k: v if k in ("g","id") else float(v) for k,v in r.items()}
                for r in csv.DictReader(stream)]


def verify(path,row,ref):
    txt=(path/"log").read_text()
    if "Converged" not in txt or not txt.rstrip().endswith("FINISH"):
        raise ValueError(path)
    result=read(path,row["g"],row["f"],row["c"],row["R"],int(row["n"]),row["ds"],row["tol"],ref)
    for key,value in result.items():
        if value!=row[key] and abs(value-row[key])>1e-12:
            raise ValueError((path,key,value,row[key]))


def collect(cmc,cells,out):
    roots,steps,trials=[],[],[]
    with ZipFile(out/"checks.zip","w",ZIP_DEFLATED) as z:
        for spec in settings():
            folder=cmc/tag(spec)
            row,=load(folder/"root.csv")
            for point in load(folder/"steps.csv"):
                path=folder/f"{int(point['step']):02d}"
                verify(path,point,True)
                steps.append(dict(point,id=folder.name))
            if not row["olo"]>0>row["ohi"] or abs(row["omega"])>=1e-6:
                raise ValueError(folder)
            if any(row[k]!=point[k] for k in point):
                raise ValueError("unmatched final root")
            roots.append(dict(row,id=folder.name))
            for file in ("param","command","in.w","log","h","c","w"):
                z.write(path/file,f"roots/{folder.name}/{file}")
        full=grid()+[(f,c,g,2) for f,c,g,_ in grid()]+edges(cells)+infill(cells)
        for f,c,g,m in full:
            folder=cells/f"m{m}_{f:.3f}_{c:.3f}_{g}"
            curve=load(folder/"curve.csv")
            best,=load(folder/"opt.csv")
            if min(curve,key=lambda p:p["F"])!=best or not (
                    min(p["R"] for p in curve)<best["R"]<max(p["R"] for p in curve)):
                raise ValueError(folder)
            for row in curve:
                path=folder/f"{int(row['step']):02d}"
                verify(path,row,False)
                trials.append(dict(row,m=m,best=int(row==best)))
                if row==best and m==2 and c==.7 and f in (.125,.3,.425):
                    for file in ("param","command","in.w","log","c","w"):
                        z.write(path/file,f"phase/{folder.name}/{file}")
    save(out/"roots.csv",roots)
    save(out/"steps.csv",steps)
    save(out/"trials.csv",trials)


def rich(coarse,fine):
    return (4*fine-coarse)/3


def extrapolate(roots):
    data={(r["g"],r["R"],r["dr"],r["ds"]):r["bulk"] for r in roots if r["tol"]==1e-8}
    results=[]
    for g,R,h,s in sorted(data):
        if (g,R,h,2*s) not in data or 2*s>.0025:
            continue
        def contour(x):
            return rich(data[g,R,x,2*s],data[g,R,x,s])
        both=""
        if (g,R,2*h,s) in data and (g,R,2*h,2*s) in data:
            both=rich(contour(2*h),contour(h))
        results.append(dict(g=g,R=R,dr_fine=h,ds_fine=s,bulk=data[g,R,h,s],
                            contour_limit=contour(h),both_limit=both))
    return results


def convexity(column,m):
    """Lower convex envelope at fixed chain architecture, including pure B."""
    def slope(a,b):
        return (b[1]-a[1])/(b[0]-a[0])
    hull=[(0.,-1.)]
    for r in column:
        x=(r["c"],r[f"min{m}"])
        while len(hull)>1 and slope(hull[-2],hull[-1])>slope(hull[-1],x):
            hull.pop()
        hull.append(x)
    for r in column:
        c=r["c"]
        left,right=next((a,b) for a,b in zip(hull,hull[1:]) if a[0]<=c<=b[0])
        lift=r[f"min{m}"]-left[1]-slope(left,right)*(c-left[0])
        if lift<1e-12:
            lift=0.
        if m==1:
            r["coarse_lift"]=lift
        else:
            r.update(above_hull=lift,hull_lo=left[0] if lift else c,
                     hull_hi=right[0] if lift else c)


def phase_tables(trials):
    db={(int(t["m"]),t["f"],t["c"],t["g"]):t for t in trials if t["best"]}
    fs=sorted(set(f for f,c,g,m in grid()))
    cs=sorted(set(c for f,c,g,m in grid()))
    results=[]
    for f in fs:
        column=[]
        for c in cs:
            row=dict(f=f,c=c,DIS=homogeneous(c,f))
            for m in (1,2):
                values={g:db[m,f,c,g]["F"] for g in "SCL"}
                values["D"]=row["DIS"]
                first,second=sorted(values,key=values.get)[:2]
                row[f"winner{m}"]=first
                row[f"min{m}"]=values[first]
                row[f"gap{m}"]=values[second]-values[first]
                if m==2:
                    row.update({g:values[g] for g in "SCL"})
                    row.update({"R_"+g:db[m,f,c,g]["R"] for g in "SCL"})
                    row.update(F=values[first],runner=second)
            column.append(row)
        for m in (1,2):
            convexity(column,m)
        results.extend(column)
    crossings=[]
    for c in cs:
        line=[r for r in results if r["c"]==c]
        for a,b in zip(line,line[1:]):
            u,v=a["winner2"],b["winner2"]
            if u==v:
                continue
            item=dict(pair=u+v,c=c,left=a["f"],right=b["f"])
            for m in (1,2,4):
                def diff(f):
                    return db[m,f,c,u]["F"]-db[m,f,c,v]["F"]
                x,y=diff(a["f"]),diff(b["f"])
                if not x<0<y:
                    raise ValueError(("refine crossover",item,m,x,y))
                item[f"cross{m}"]=a["f"]-x*(b["f"]-a["f"])/(y-x)
            item["shift"]=abs(item["cross4"]-item["cross2"])
            samples=[round(a["f"]+.005*j,3) for j in range(6)]
            for m in (1,2):
                xys=[(x,db[m,x,c,u]["F"]-db[m,x,c,v]["F"]) for x in samples]
                ((left,yl),(right,yr)),=[(p,q) for p,q in zip(xys,xys[1:]) if p[1]<0<=q[1]]
                item[f"refined{m}"]=left-yl*(right-left)/(yr-yl)
            item.update(lo=left,hi=right,interpolation_shift=abs(item["refined2"]-item["cross2"]))
            crossings.append(item)
    return results,crossings


def derive(data,out):
    out.mkdir(exist_ok=True,parents=True)
    roots=load(data/"roots.csv")
    if len(roots)!=len(settings()):
        raise ValueError("incomplete root table")
    limits=extrapolate(roots)
    phases,cross=phase_tables(load(data/"trials.csv"))
    for name,rows in [("limits",limits),("phases",phases),("boundaries",cross)]:
        save(out/(name+".csv"),rows)
    print(len(roots),"roots,",len(phases),"phase points,",len(cross),"crossings")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--collect",action="store_true",help="audit raw runs and write source CSVs")
    ap.add_argument("--cmc",type=Path,default=Path("output/cmc"))
    ap.add_argument("--cells",type=Path,default=Path("output/cells"))
    ap.add_argument("--out",type=Path,default=Path("output/cmc-report"))
    args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    if args.collect:
        collect(args.cmc,args.cells,args.out)
    derive(args.out if args.collect else ROOT/"data/cmc",args.out)
