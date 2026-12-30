"""Drive the pinned PSCF++ binary for canonical AB/B cells (both chains N=1)."""
from pathlib import Path
from io import StringIO
import math
import re
import subprocess
from zipfile import ZipFile
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
BIN = ROOT/"output/pscfpp/bin/pscf_1d"
GEO = {"S": "Spherical", "C": "Cylindrical", "L": "Planar"}
DIM = {"S": 3, "C": 2, "L": 1}
CHI = 88.5
V0 = .045787


def seed(g):
    with ZipFile(ROOT/"data/pscfpp/results.zip") as z:
        return np.loadtxt(StringIO(z.read(("sphere" if g=="S" else "cylinder")+"/out/w")
                                   .decode()), skiprows=2)[:, 1:]


def homogeneous(c, f):
    return c*math.log(c) + (1-c)*math.log1p(-c) - 1 + CHI*f*c*(1-f*c)


def parameters(g, f, c, R, n, ds, tol):
    return f"""System{{
 Mixture{{
   nMonomer 2
   monomers 1.0 1.0
   nPolymer 2
   Polymer{{
      type linear
      nBlock 2
      blocks 0 {f:.14g}
             1 {1-f:.14g}
      phi {c:.15g}
   }}
   Polymer{{
      type linear
      nBlock 1
      blocks 1 1.0
      phi {1-c:.15g}
   }}
   vMonomer {V0}
   ds {ds:.15g}
 }}
 Interaction{{
   chi( 0 1 {CHI} )
 }}
 Domain{{
   mode {GEO[g]}
   xMax {R:.14g}
   nx {n}
 }}
 AmIterator{{
   epsilon {tol:.4g}
   maxItr 1200
   maxHist 40
   errorType maxResid
 }}
}}
"""


def solve(path, g, f, c, R, dr, ds, init, tol=1e-8, ref=True, binary=BIN):
    n = round(R/dr)+1
    path.mkdir(parents=True, exist_ok=True)
    x = np.linspace(0, R, n)
    if isinstance(init, tuple):
        size, w = init
        w = np.column_stack([np.interp(x, np.linspace(0, size, len(w)), v) for v in w.T])
    else:
        a = .5*(1-np.tanh((x-init)/.064))
        w = CHI*np.c_[1-a,a]
    (path/"param").write_text(parameters(g,f,c,R,n,ds,tol))
    np.savetxt(path/"in.w", np.column_stack([np.arange(n),w]), fmt="%d %.13e %.13e",
               comments="", header=f"nx {n}\nnm 2")
    cmd = "READ_W in.w\nITERATE\nWRITE_C c\nWRITE_W w\n"
    if ref:
        cmd += "COMPARE_HOMOGENEOUS 1 h\n"
    (path/"command").write_text(cmd+"FINISH\n")
    with (path/"log").open("w") as out:
        result = subprocess.run([binary, "-p","param","-c","command"], cwd=path,
                                stdout=out, stderr=subprocess.STDOUT)
    log = (path/"log").read_text()
    if result.returncode or "Converged" not in log or not log.rstrip().endswith("FINISH"):
        raise RuntimeError(str(path)+"\n"+log[-300:])
    return read(path, g,f,c,R,n,ds,tol,ref), np.loadtxt(path/"w",skiprows=2)[:,1:]


def read(path,g,f,c,R,n,ds,tol,ref):
    log = (path/"log").read_text()
    itr, err = re.findall(r"Iteration\s+(\d+),\s+error\s+=\s*(\S+)",log)[-1]
    F = float(log.split("fHelmholtz")[1].split()[0])
    fields = np.loadtxt(path/"c",skiprows=2)
    a = fields[:,1]
    packing = abs(fields[:,1:].sum(1)-1).max()
    wt = np.arange(n,dtype=float)**(DIM[g]-1)
    wt[0] = {"S":1/24, "C":1/8, "L":.5}[g]
    wt[-1] *= .5
    mean_error = abs(np.average(a,weights=wt)-c*f)
    if not (float(err)<=tol and packing<1e-6 and mean_error<1e-7 and math.isfinite(F)):
        raise ValueError((path,err,packing,mean_error))
    crossings = np.flatnonzero((a[:-1]-.5)*(a[1:]-.5)<0)
    if len(crossings)!=1 or a[0]<.8 or a[-1]>.2:
        raise ValueError((path,"wrong branch",a[0],a[-1],len(crossings)))
    i = crossings[0]
    core = R/(n-1)*(i+(a[i]-.5)/(a[i]-a[i+1]))
    row = dict(g=g,f=f,c=c,R=R,n=n,dr=R/(n-1),ds=ds,tol=tol,iteration=int(itr),
               residual=float(err),packing=packing,mean_error=mean_error,core=core,
               center=a[0],edge=a[-1],F=F,delta=F-homogeneous(c,f))
    if ref:
        h = (path/"h").read_text()
        bulk, excess = map(float,h.split("Species:")[1].strip().splitlines()[1].split()[2:])
        row.update(bulk=bulk,excess=excess,omega=float(h.split("Phi (ex)")[1].split()[1]),
                   dp=float(h.split("delta p")[1].split()[1]))
    return row
