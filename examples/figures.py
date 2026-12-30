"""Regenerate the figures and small numerical tables in the tutorial."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from lamella import solve
from rpa import spinodal, threshold

root = Path(__file__).resolve().parents[1]
blue, orange, dark = "#006B78", "#C75225", "#192E47"
plt.rcParams.update({"axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#92A6AE", "axes.titleweight": "bold",
                     "axes.titlepad": 12, "axes.titlelocation": "left",
                     "text.color": dark, "axes.labelcolor": dark,
                     "xtick.color": dark, "ytick.color": dark, "font.size": 11,
                     "lines.linewidth": 2.4, "legend.frameon": False})


def panels():
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#E1E8EA")
    return fig, *axes


def save_table(name, data, labels):
    np.savetxt(root/"data"/(name+".csv"), data, delimiter=",",
               header=labels, comments="", fmt="%.11g")


def stability():
    fig, ax, bx = panels()
    k = np.linspace(0.5, 4, 400)
    for f, col in [(0.5, blue), (0.3, orange)]:
        ax.plot(k, threshold(k, f), color=col, label=f"f = {f}")
        ax.scatter(*spinodal(f), color=col)
    ax.set(title="A   Cost of a composition wave", xlabel=r"$k = q R_g$",
           ylabel=r"Threshold $\chi N$", ylim=(8, 33))
    ax.legend()
    fs = np.linspace(.15, .85, 71)
    vals = np.array([spinodal(f) for f in fs])
    bx.plot(fs, vals[:, 1], color=blue)
    bx.scatter(.5, spinodal()[1], color=orange, zorder=4)
    bx.annotate("10.495", (.5, 10.495), xytext=(.5, 17), ha="center",
                arrowprops=dict(arrowstyle="->", color=orange))
    bx.set(title="B   Disordered-phase spinodal", xlabel="A fraction, f",
           ylabel=r"Minimum threshold $(\chi N)_s$")
    save_table("spinodal", np.c_[fs, vals], "f,k_star,chiN_spinodal")
    fig.savefig(root/"figures/rpa.png", dpi=175)


def lamella():
    lengths = np.linspace(3, 4.4, 15)
    samples = [solve(length=L) for L in lengths]
    energies = np.array([s.energy for s in samples])
    ranges = [np.ptp(s.a) for s in samples]
    if min(ranges) < .5:
        raise RuntimeError("lost the lamellar branch")
    save_table("period", np.c_[lengths, energies, ranges], "D_over_Rg,F,range_A")
    j = energies.argmin()
    if j == 0 or j == len(lengths)-1:
        raise RuntimeError("expand period range")
    fit = np.polyfit(lengths[j-1:j+2], energies[j-1:j+2], 2)
    print("local quadratic D/Rg:", -fit[1]/(2*fit[0]))
    s = samples[j]
    save_table("profile", np.c_[s.x, s.a, s.b, s.p, s.u], "x,phiA,phiB,p,u")
    fig, ax, bx = panels()
    for phi, label, col in [(s.a, "A", blue), (s.b, "B", orange)]:
        ax.plot(np.r_[s.x, lengths[j]], np.r_[phi, phi[0]], color=col, label=label)
    ax.set(title=f"A   Lamellar profile at D = {lengths[j]:.1f} Rg",
           xlabel=r"Position $r/R_g$", ylabel="Volume fraction", ylim=(0, 1))
    ax.legend(loc="center", ncol=2)
    bx.plot(lengths, energies, "o-", color=blue, markersize=4)
    bx.scatter(lengths[j], energies[j], s=65, color=orange, zorder=4)
    bx.set(title="B   Selecting a period", xlabel=r"Period $D/R_g$",
           ylabel=r"Free energy $F/(n k_B T)$")
    fig.savefig(root/"figures/lamella.png", dpi=175)

    fig, ax, bx = panels()
    for depth, label, col in [(0, "Linear", orange), (8, "Anderson", blue)]:
        h = solve(depth=depth).history
        ax.semilogy(np.arange(len(h))+1, h.max(axis=1), color=col, label=label)
    ax.set(title="A   Self-consistency", xlabel="Field evaluations",
           ylabel="Maximum residual")
    ax.legend()
    grids = [(16, 100), (32, 100), (128, 100)] + [(64, n) for n in (50, 100, 200, 400)]
    table = np.array([(nx, ns, solve(nx=nx, ns=ns).energy) for nx, ns in grids])
    save_table("resolution", table, "nx,ns,F")
    ns, energy = table[-4:, 1:].T
    bx.loglog(ns[:-1], abs(np.diff(energy)), "o-", color=blue, label="Computed")
    bx.loglog(ns[:-1], .0008*(50/ns[:-1])**2, "--", color=orange,
              label=r"$\propto N_s^{-2}$")
    bx.set(title="B   Contour discretization", xlabel=r"Intervals $N_s$",
           ylabel=r"$|F(N_s)-F(2N_s)|$ per chain")
    bx.set_xticks(ns[:-1], ["50", "100", "200"])
    bx.minorticks_off()
    bx.legend()
    fig.savefig(root/"figures/convergence.png", dpi=175)


if __name__ == "__main__":
    stability()
    lamella()
