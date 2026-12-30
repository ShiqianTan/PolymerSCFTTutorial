"""Audit the 18 jobs and write numerical tables from disk or a saved ZIP."""
import argparse
import csv
from io import StringIO
from pathlib import Path
import re
import zipfile

import numpy as np

if __package__:
    from .run import PHASES, REV
else:
    from run import PHASES, REV

ROOT = Path(__file__).resolve().parents[1]
SINGLE = ["sphere", "sphere_nr", "sphere_mu", "sphere_fine",
          "cylinder", "cylinder_nr", "cylinder_blocks", "cylinder_fine"]
SWEEPS = {"sweep_phi": "csl", "sweep_mu": "gs"}
JOBS = [*SINGLE, *SWEEPS, *PHASES, *["match_"+p for p in PHASES]]


def check(ok, msg):
    if not ok:
        raise ValueError(str(msg))


def number(text, key):
    return float(re.search(r"(?m)^\s*"+re.escape(key)+r"\s*=?\s*(\S+)", text)[1])


def iterations(case, count=1):
    text = (case/"log").read_text()
    seq = re.findall(r"iteration\s+(\d+)\s*,\s*error\s*=\s*(\S+)\s+Converged", text, re.I)
    check(text.rstrip().endswith("FINISH") and len(seq) == count, case)
    tol = number((case/"param").read_text(), "epsilon")
    check(all(0 <= float(err) <= tol for _, err in seq), case)
    return [(int(k), float(err)) for k, err in seq]


def weights(n, sphere):
    """Domain::spatialAverage for xMin=0, non-shell domains."""
    w = np.arange(n, dtype=float)**(2 if sphere else 1)
    w[0] = 1/24 if sphere else 1/8
    w[-1] *= .5
    return w/w.sum()


def radial(name, k, thermo, ref, field, convergence):
    sphere = not name.startswith("cylinder")
    _, phi, mu = map(float, thermo.split("polymers:")[1].strip().splitlines()[1].split())
    _, _, bulk, dv = map(float, ref.split("Species:")[1].strip().splitlines()[1].split())
    V, omega = number(ref, "V(tot)/v"), number(ref, "Phi (ex)")
    np.testing.assert_allclose([V, omega, dv],
                     [(4*np.pi*4**3/3 if sphere else np.pi*4**2)/.045787,
                      -number(ref, "delta p")*V, (phi-bulk)*V], rtol=1e-8, atol=1e-8)
    c = np.loadtxt(StringIO(field.read_text()), skiprows=2)
    a = c[:, 1]
    n = len(a)
    check(c.shape == (801 if name.endswith("_fine") else 401, 3), field)
    np.testing.assert_array_equal(c[:, 0], np.arange(n))
    error = abs(c[:, 1:].sum(1)-1).max()
    mean = weights(n, sphere) @ a
    check(error < 5e-6 and abs(mean-.125*phi) < 1e-7, field)
    i, = np.flatnonzero((a[:-1] >= .5) & (a[1:] < .5))
    radius = (i + (a[i]-.5)/(a[i]-a[i+1]))*4/(n-1)
    return dict(case=name, step=k, nx=n, iteration=convergence[0], error=convergence[1],
                phi=phi, mu=mu, phi_homo=bulk, deltaV=dv, omega_ex=omega,
                F_ex=number(ref, "F (ex)"), f=number(thermo, "fHelmholtz"),
                R_half=radius, A_center=a[0], A_edge=a[-1], mean_A=mean, packing=error)


def periodic(case, phase, old=None):
    name = case.name
    iteration, error = iterations(case)[0]
    text = (case/"log").read_text()
    inp = (case/"param").read_text()
    f = float(inp.split("blocks[")[1].split()[1])
    X = float(inp.split("chi(")[1].split()[2])
    mesh = re.search(r"mesh\s+([\d ]+)", inp)[1].split()
    energy = number(text, "fHelmholtz")
    cell = float(text.split("cellParams:")[1].split()[1])
    delta = energy-(X*f*(1-f)-1)
    row = dict(case=name, f=f, chiN=X, mesh="x".join(mesh), iteration=iteration,
               error=error, F=energy, delta=delta, cell=cell, edge_Rg=cell*np.sqrt(6))
    if old is not None:
        ref, = [r for r in old if r["case"] == phase and abs(float(r["chi"])-X) < 1e-6]
        check(ref["grid"] == row["mesh"] and float(ref["f"]) == f and
              float(ref["ds"]) == number(inp, "ds") == .01, name)
        c = np.loadtxt(StringIO((case/"out/c.rf").read_text()), skiprows=15)
        packing = np.max(abs(c.sum(1)-1))
        check(c.shape == (np.prod(list(map(int, mesh))), 2) and packing < 1e-6 and
              abs(c[:, 0].mean()-f) < 1e-7 and np.ptp(c[:, 0]) > .5, name)
        row.update(delta_old=float(ref["delta"]), cell_old=float(ref["cell"]),
                   abs_dF=abs(delta-float(ref["delta"])), abs_da=abs(cell-float(ref["cell"])),
                   packing=packing)
    return row


def audit(raw):
    single, sweep, profiles = [], [], []
    for name in SINGLE:
        d = raw/name
        single.append(radial(name, 0, (d/"log").read_text(), (d/"out/h").read_text(),
                             d/"out/c", iterations(d)[0]))
        if name in ("sphere", "cylinder_blocks"):
            b = np.loadtxt(StringIO((d/"out/b").read_text()), skiprows=3)
            c = np.loadtxt(StringIO((d/"out/c").read_text()), skiprows=2)
            np.testing.assert_allclose(c[:, 1:], np.c_[b[:, 1], b[:, 2]+b[:, 3]], atol=2e-9)
            if name == "cylinder_blocks":
                check((raw/"cylinder/out/c").read_bytes() == (d/"out/c").read_bytes(), name)
            for i, a, corona, homo in b:
                profiles.append(dict(case=name, r=i*.01, A=a, B_block=corona, B_homo=homo))
    for name, folder in SWEEPS.items():
        d = raw/name
        seq = iterations(d, 202)[1:]  # initial ITERATE, then sweep points 0..200
        for k, conv in enumerate(seq):
            state = (d/folder/f"{k}.stt").read_text()
            row = radial(name, k, state, state, d/folder/f"{k}.c", conv)
            control = (row["phi"]-.018223+.01222*k/200 if name == "sweep_phi"
                       else row["mu"]-5.60908591992-.4*k/200)
            check(abs(control) < 1e-9, (name, k))
            sweep.append(row)
    old = list(csv.DictReader((ROOT/"data/pscf/matched.csv").read_text().splitlines()))
    return {"micelles": single, "profiles": profiles, "sweeps": sweep,
            "official": [periodic(raw/p, p) for p in PHASES],
            "matched": [periodic(raw/("match_"+p), p, old) for p in PHASES]}


def archive(raw, path, source):
    """Save inputs, logs, radial fields, sweep state files and selected periodic fields."""
    with zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
        z.write(source/"LICENSE", "LICENSE")
        z.writestr("ORIGIN.txt", f"Inputs from https://github.com/dmorse/pscfpp/tree/{REV}/examples "
                   "(GPL v3 or later, see LICENSE). Filenames normalized. Tutorial changes: "
                   "cylinder_blocks adds block and junction outputs, *_fine interpolates the "
                   "initial fields and doubles radial intervals, match_* modifies parameters, "
                   "seeds and commands. See pscfpp/run.py. Logs and outputs generated locally.")
        for name in JOBS:
            case = raw/name
            files = [case/x for x in ("param", "command", "log")]
            files += list((case/"in").glob("*"))
            if name in SINGLE or name in SWEEPS:
                files += list((case/"out").glob("*"))
            else:
                files += [case/"out/w.bf"]
                if name.startswith("match_"):
                    files += [case/"out/c.rf", case/"out/c.bf"]
            if name in SWEEPS:
                folder = case/SWEEPS[name]
                files += [folder/"log", folder/"0.w", folder/"200.w"]
                files += list(folder.glob("*.stt"))+list(folder.glob("*.c"))
            for f in sorted(files):
                if f.is_file() and not f.name.startswith("."):
                    z.write(f, f.relative_to(raw))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=Path("output/pp"))
    ap.add_argument("--source", type=Path, default=Path("output/pscfpp"))
    ap.add_argument("--out", type=Path, default=ROOT/"data/pscfpp")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.raw.is_file():
        with zipfile.ZipFile(args.raw) as z:
            tables = audit(zipfile.Path(z))
    else:
        tables = audit(args.raw)
        archive(args.raw, args.out/"results.zip", args.source)
    for name, rows in tables.items():
        with (args.out/(name+".csv")).open("w", newline="") as stream:
            writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(name, len(rows))
