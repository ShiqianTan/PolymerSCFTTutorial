"""Audit the legacy examples and compare f=0.36 branches with the Python solver."""
import argparse
import csv
from pathlib import Path
import zipfile

import numpy as np


def get(lines, key):
    return lines[lines.index(key)+1].strip("'")


def floats(lines, key):
    return [float(x) for x in get(lines, key).split()]


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect(root):
    """For the supplied single-polymer canonical inputs, not a general PSCF parser."""
    rows = []
    for param in sorted(root.rglob("param")):
        folder = param.parent
        case = folder.relative_to(root).as_posix()
        if (folder/"exitcode").read_text().strip() != "0" or not (
                folder/"log").read_text().strip().endswith("FINISH"):
            raise ValueError("incomplete run: "+case)
        cfg = list(map(str.strip, param.read_text().splitlines()))
        steps = int(float(get(cfg, "s_max"))) if "SWEEP" in cfg else 0
        for j in range(steps+1):
            base = folder/"out"
            prefix = str(j)+"." if steps else ""
            summary, rho, omega = [base/(prefix+name) for name in ["out", "rho", "omega"]]
            lines = list(map(str.strip, summary.read_text().splitlines()))
            val = lambda k: float(get(lines, k))
            error, tol = val("final_error"), val("error_max")
            F, F0 = val("f_Helmholtz"), val("f_homo")
            lengths = floats(lines, "block_length")
            phi = val("phi_chain")
            solvent = val("phi_solvent") if "phi_solvent" in lines else 0.
            expected = [x*phi for x in lengths] + ([solvent] if solvent else [])
            start = lines.index("chi")+1
            chi = " ".join(" ".join(s.split()) for s in lines[start:start+len(expected)-1])
            nstar = int(val("N_star"))
            for path in (rho, omega):
                data = np.loadtxt(path, skiprows=15)
                if len(data) != nstar or not np.isfinite(data).all():
                    raise ValueError(f"invalid field {path}")
                if path == rho:
                    mean_error = np.max(abs(data[0,:len(expected)]-expected))
                    coef = data[:,:len(expected)].sum(axis=1)
                    coef[0] -= 1
                    packing = np.max(abs(coef))
            if not (0 <= error <= tol and np.isfinite([F, F0]).all()
                    and mean_error < 1e-6 and packing < max(1e-6, 5*tol)):
                raise ValueError(f"failed audit {summary}: {error}, {mean_error}, {packing}")
            rows.append(dict(case=case, step=j, f=lengths[0],
                             blocks=" ".join(map(str, lengths)), phi_chain=phi,
                             solvent_size=val("solvent_size") if solvent else "",
                             kuhn=" ".join(get(lines, "kuhn").split()), chi=chi,
                             group=get(lines, "group_name"), grid="x".join(get(lines,"ngrid").split()),
                             ds=val("chain_step"), cell=" ".join(get(lines,"cell_param").split()),
                             algo=get(lines, "itr_algo"), nstar=nstar,
                             iterations=int(val("iterations")), tolerance=tol, final_error=error,
                             mean_error=mean_error, max_packing_coefficient=packing,
                             f_Helmholtz=F, f_homo=F0, delta=round(F-F0,12)))
    if not rows:
        raise ValueError(f"no runs in {root}")
    return rows


def plot(matched, grid, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.1), layout="constrained")
    for axis in (ax, bx):
        axis.spines[["right","top"]].set_visible(False)
        axis.grid(axis="y", color="#e1e9ee")
        axis.set_axisbelow(True)
    for name, color in zip(("lam", "hex", "bcc", "gyr"), ("#763b87", "#008677", "#4868BB", "#dc5a2a")):
        vals = sorted((round(float(r["chi"])), r["delta"]) for r in matched if r["case"] == name)
        ref = {round(float(r["chi"])):r["delta"] for r in matched if r["case"]=="hex"}
        ax.plot([x for x, y in vals], [y-ref[x] for x, y in vals], "o-", lw=2, ms=4,
                color=color, label="G" if name=="gyr" else name.upper())
    ax.set(xlabel=r"$\chi N$", ylabel=r"$(F-F_{\rm HEX})/(n k_B T)$")
    ax.set_title("A   Four branches at f = 0.36", loc="left", fontweight="bold")
    ax.legend(frameon=False, ncol=2)
    for i, (name, color) in enumerate(zip(("A", "B", "Solvent"), ("#008677", "#dc5a2a", "#4868BB"))):
        y = grid[:,i]
        bx.plot(np.linspace(0,1,len(y)+1), np.r_[y,y[0]], label=name, color=color, lw=2)
    bx.set_title("B   Selective solvent in a lamella", loc="left", fontweight="bold")
    bx.set(xlabel="Position / period", ylabel="Volume fraction", ylim=(-.03,1.15))
    bx.legend(frameon=False, ncol=3, loc="upper center")
    fig.savefig(out/"comparison.png", dpi=180)
    plt.close(fig)


def analyze(raw, matched, refine, out, python_csv):
    out.mkdir(parents=True, exist_ok=True)
    original, extra, checks = collect(raw), collect(matched), collect(refine)
    if (len(original), len(extra), len(checks)) != (70, 24, 2):
        raise ValueError("expected complete upstream set and four extra sweeps")
    write(out/"upstream.csv", original)
    write(out/"matched.csv", extra)
    write(out/"refinement.csv", checks)
    data = np.loadtxt(raw/"solution/lam/out/rho_rgrid", skiprows=15)
    np.savetxt(out/"solution_lam.csv", np.c_[np.arange(len(data))/len(data), data],
               fmt="%.9f", delimiter=",", header="r_over_D,A,B,solvent", comments="")
    print("solution/lam mean", data.mean(0), "max packing error", abs(data.sum(1)-1).max())
    with python_csv.open() as stream:
        ref, = [r for r in csv.DictReader(stream) if float(r["X"]) == 20 and float(r["f"]) == .36]
    comparison = []
    for r in extra:
        if abs(float(r["chi"])-20) < 1e-6:
            phase = "G" if r["case"] == "gyr" else r["case"].upper()
            comparison.append(dict(phase=phase, pscf_delta=r["delta"], python_delta=ref[phase],
                                   pscf_edge_Rg=float(r["cell"])*np.sqrt(6),
                                   python_edge_Rg=ref[phase+"_edge"],
                                   abs_diff=abs(r["delta"]-float(ref[phase]))))
    write(out/"crosscheck.csv", comparison)
    plot(extra, data, out)
    with zipfile.ZipFile(out/"results.zip","w",zipfile.ZIP_DEFLATED) as archive:
        for tag, root in (("upstream", raw), ("matched", matched), ("refine", refine)):
            for param in sorted(root.rglob("param")):
                case = param.parent
                for path in [case/"exitcode", case/"log", *sorted((case/"out").glob("*"))]:
                    if path.is_file():
                        archive.write(path, tag+"/"+path.relative_to(root).as_posix())
    for rows in [original, extra, checks]:
        print(len(rows), "states from", len(set(r["case"] for r in rows)), "inputs")
        for k in ["mean_error", "max_packing_coefficient", "final_error"]:
            print(k, max(r[k] for r in rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=Path("output/pscf"))
    ap.add_argument("--matched", type=Path, default=Path("output/matched/results"))
    ap.add_argument("--refine", type=Path, default=Path("output/check-g/results"))
    ap.add_argument("--out", type=Path, default=Path("output/pscf-report"))
    ap.add_argument("--python-csv", type=Path, default=Path("data/refined/phases.csv"))
    analyze(**vars(ap.parse_args()))
