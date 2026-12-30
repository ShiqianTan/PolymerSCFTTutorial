"""Plot radial profiles, continuation paths and the periodic benchmark (NumPy + Matplotlib)."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

INK, TEAL, ORANGE, BLUE = "#15304b", "#007c78", "#cf5717", "#5967b0"
plt.rcParams.update({"font.size": 10, "axes.titlesize": 12, "axes.titleweight": "bold",
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b8c9d4", "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": INK, "ytick.color": INK, "legend.frameon": False,
                     "grid.color": "#e0e8ee", "axes.axisbelow": True})


def load(folder, name):
    return np.genfromtxt(folder/(name+".csv"), names=True, delimiter=",",
                         dtype=None, encoding="utf-8")


def profiles(folder):
    data = load(folder, "profiles")
    summary = load(folder, "micelles")
    fig = plt.figure(figsize=(11, 6.8))
    grid = fig.add_gridspec(2, 2, width_ratios=(1, 2.4), left=.05, right=.97, top=.827,
                            bottom=.09, hspace=.43, wspace=.20)
    fig.text(.048, .95, "Where does the diblock go?", weight="bold", size=18)
    fig.text(.05, .897, "AB in B homopolymer    /    Radial SCFT    /    Local volume fractions"
             "    /    Same length scale in both sections", color="#47627a", size=11)
    x, y = np.meshgrid(*[np.linspace(-1.35, 1.35, 401)]*2)
    for i, (name, title, distance) in enumerate([
            ("sphere", "Sphere  /  central section", np.hypot(x, y)),
            ("cylinder_blocks", "Cylinder  /  axial section", abs(x))]):
        sub = data[data["case"] == name]
        row, = summary[summary["case"] == name]
        r = sub["r"]
        layers = np.array([sub[key] for key in ("A", "B_block", "B_homo")])
        colors = [TEAL, ORANGE, "#e3e9f7"]
        rgb = np.array([matplotlib.colors.to_rgb(c) for c in colors])
        image = np.stack([np.interp(distance, r, v) for v in layers], axis=-1) @ rgb
        ax = fig.add_subplot(grid[i, 0])
        ax.imshow(image.clip(0, 1), extent=(-1.35, 1.35, -1.35, 1.35), origin="lower")
        ax.set_axis_off()
        ax.set_title(title, pad=9)
        ax.plot([-.99, -.49], [-1.12]*2, color=INK, lw=2)
        ax.text(-.39, -1.12, "0.5", va="center", fontsize=9)
        ax = fig.add_subplot(grid[i, 1])
        ax.grid(axis="y")
        ax.axvline(row["R_half"], color=INK, ls=":", lw=1.2)
        for curve, color, label in zip(layers, [TEAL, ORANGE, BLUE],
                                       ["A block", "B block", "B homopolymer"]):
            ax.plot(r, curve, color=color, label=label, lw=2.3)
        ax.set(xlim=(0, 2.1), ylim=(0, 1.04), xlabel="Radius  r", ylabel="Volume fraction")
        ax.set_title(r"$\bar\phi_{AB}$ = %.4f%%    /    $R_{1/2}$ = %.4f" %
                     (row["phi"]*100, row["R_half"]), loc="left")
        ax.legend(loc="center right")
    return fig


def sweeps(folder):
    a = load(folder, "sweeps")
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.35))
    fig.subplots_adjust(left=.065, right=.98, top=.73, bottom=.16, wspace=.34)
    fig.text(.049, .904, "Following the spherical micelle", weight="bold", size=17)
    for j, title in enumerate(["Core radius vs loading", "Turning point (zoom)", "Excess grand potential"]):
        axes[j].set_title(title, loc="left", pad=12)
        axes[j].grid()
    for case, col, label in [("sweep_phi", TEAL, "Fixed composition at each step"),
                             ("sweep_mu", ORANGE, "Fixed chemical potentials at each step")]:
        v = a[a["case"] == case]
        for j, ax in enumerate(axes):
            x, y = (v["deltaV"], v["omega_ex"]) if j == 2 else (100*v["phi"], v["R_half"])
            ax.plot(x, y, lw=2.4, color=col, label=label)
            ax.scatter(x[[0, -1]], y[[0, -1]], s=26, color=col, zorder=4)
    for ax in axes[:2]:
        ax.set(xlabel=r"Total AB volume fraction  (%)", ylabel=r"Core radius  $R_{1/2}$")
    axes[1].set(xlim=(.58, .69), ylim=(.195, .28))
    idx = np.argmin(v["phi"])
    axes[1].annotate("step %d\n%.4f%%" % (idx, v["phi"][idx]*100),
                     (v["phi"][idx]*100, v["R_half"][idx]), xytext=(.628,.244),
                     va="center", arrowprops={"arrowstyle":"->","color":INK})
    axes[2].set(xlabel=r"Excess AB  $\Delta V_{AB}/v$", ylabel=r"$\Delta\Omega\,/\,k_BT$")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper right",
               bbox_to_anchor=(.99,.977), ncol=2)
    return fig


def compare(folder):
    a = np.sort(load(folder, "matched"), order="delta")
    fig, (left, right) = plt.subplots(1, 2, figsize=(10.8, 3.9))
    fig.subplots_adjust(top=.72, bottom=.19, left=.085, right=.965, wspace=.25)
    fig.text(.05, .9, "Periodic benchmark", size=17, weight="bold")
    fig.text(.42, .9, r"$f_A=0.36$     $\chi N=20$     $ds=0.01$     Flexible unit cells", size=12)
    for ax in (left, right):
        ax.set_yticks(range(4), [s.split("_")[1].upper().replace("GYR", "G") for s in a["case"]])
        ax.invert_yaxis()
        ax.grid(axis="x")
    for key, offset, col, label in [("delta_old", -.11, BLUE, "Fortran"), ("delta", .11, TEAL, "C++")]:
        left.scatter(a[key], np.arange(4)+offset, s=45, color=col, label=label)
    left.legend(loc="center right")
    left.set_title("Free energy relative to DIS", loc="left", pad=11)
    left.set_xlabel(r"$\Delta F$  ($k_BT$ per chain)")
    right.barh(np.arange(4), a["abs_dF"]*1e7, color=TEAL, height=.52)
    right.set_title("Absolute difference", loc="left", pad=11)
    right.set_xlabel(r"$|\Delta F_{\rm C++}-\Delta F_{\rm Fortran}|$  ($10^{-7}\,k_BT$ per chain)")
    return fig


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1]/"data/pscfpp")
    opt = ap.parse_args()
    for draw in (profiles, sweeps, compare):
        f = draw(opt.data)
        f.savefig(opt.data/(draw.__name__+".png"), dpi=180)
        plt.close(f)
