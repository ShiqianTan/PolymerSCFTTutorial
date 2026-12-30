"""Reproduce the 2D/3D morphology plate and phase comparison from SCFT."""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np

if __package__:
    from .scft_nd import solve
    from .morphology import components, render, interpolate
else:
    from scft_nd import solve
    from morphology import components, render, interpolate

ROOT = Path(__file__).resolve().parents[1]
INK = "#1b304b"
COLORS = dict(DIS="#9eafbf", BCC="#4868BB", HEX="#008677", G="#dc5a2a", LAM="#763b87")
plt.rcParams.update({"font.size": 11, "text.color": INK, "axes.labelcolor": INK,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#b7c5cf", "axes.titleweight": "bold",
                     "axes.titlelocation": "left", "axes.titlepad": 12,
                     "legend.frameon": False})


def plate(out):
    fig, axes = plt.subplots(2, 3, figsize=(12, 7.8),
                            gridspec_kw=dict(height_ratios=[1.1, .8]))
    fig.subplots_adjust(left=.04, right=.96, top=.89, bottom=.14, wspace=.11, hspace=.23)
    cmap = LinearSegmentedColormap.from_list("AB", ["#352f65", "#23588a", "#008e91",
                                                    "#7ec99a", "#ffdf80"])
    for j, (phase, name) in enumerate([("BCC", "Spheres"), ("HEX", "Cylinders"), ("G", "Double gyroid")]):
        s = solve(phase, n=32, ns=200)
        if s.status != "ordered":
            raise RuntimeError("lost branch: "+phase)
        print(phase, s.delta, "periodic components (size, rank)", components(s.a > .5))
        np.savez_compressed(out/(phase+".npz"), **vars(s))
        top, bot = axes[:, j]
        az, el = {"BCC": (-74, 16), "G": (-58, 22), "HEX": (-65, 24)}[phase]
        top.imshow(render(s.a, phase, az=az, el=el))
        top.set_title(f"{phase}   {name}", fontsize=15)
        top.text(0, 1, f"f = {s.f:.2f}    a/Rg = {s.edge:g}", transform=top.transAxes)
        top.axis("off")
        if phase == "HEX":
            field = np.tile(interpolate(s.a, 4), (3, 2)).T
            width, height = 3, 2*np.sqrt(3)
            label = "Cross-section  /  3 × 2 cells"
        else:
            layer = 0 if phase == "BCC" else 4
            field = np.tile(interpolate(s.a[:, :, layer], 4), (2, 2)).T
            width, height = 2, 2
            label = f"z/a = {layer/32:g}  /  2 × 2 cells"
        img = bot.imshow(field, vmin=0, vmax=1, cmap=cmap, origin="lower",
                         extent=(0, width, 0, height), interpolation="bilinear")
        bot.contour(field, [.5], colors="white", linewidths=.65, origin="lower",
                    extent=(0, width, 0, height))
        bot.tick_params(labelsize=9)
        bot.set_title(label, fontsize=10, pad=8)
    cbar = fig.colorbar(img, cax=fig.add_axes([.36, .051, .28, .016]), orientation="horizontal")
    cbar.ax.set_title(r"$\phi_A$", x=-.11, y=-1.05, pad=0)
    fig.savefig(out/"morphologies.png", dpi=170, bbox_inches="tight")
    plt.close(fig)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def comparison(coarse, refined, out):
    rows = read(coarse/"phases.csv")
    fine = read(refined/"phases.csv")
    fig, (ax, bx) = plt.subplots(2, 1, figsize=(10.3, 7.5), layout="constrained",
                                 gridspec_kw=dict(height_ratios=[1, 1.25]))
    for p, c in COLORS.items():
        pts = [(float(r["f"]), float(r["X"])) for r in rows if r["best"] == p]
        if pts:
            ax.scatter(*zip(*pts), color=c, s=107, label=p, zorder=3)
    for r in rows:
        x, y = float(r["f"]), float(r["X"])
        if r["incomplete"]:
            ax.scatter(x, y, marker="x", s=35, color=INK, zorder=4)
        if r["gap"] and float(r["gap"]) < .001:
            ax.scatter(x, y, s=192, edgecolor=INK, facecolor="none", zorder=4)
    ax.set(yticks=sorted(set(float(r["X"]) for r in rows)), ylabel=r"$\chi N$",
           xlabel="A fraction, f")
    ax.margins(y=.20)
    ax.set_title("A    Lowest free energy among sampled branches")
    ax.legend(ncol=5, loc="lower right", bbox_to_anchor=(1.01, 1.05), fontsize=10,
              handletextpad=.25, columnspacing=.65)
    ax.grid(axis="y", color="#e1e9ee")
    ax.text(.005, .035, "×  incomplete search       ○  gap < 0.001", transform=ax.transAxes, fontsize=9)
    for p, q in [("BCC", "HEX"), ("HEX", "G"), ("G", "LAM")]:
        samples = sorted((float(r["f"]), float(r[p])-float(r[q])) for r in fine
                         if float(r["X"]) == 20 and r[p] and r[q] and abs(float(r[p])-float(r[q])) < .013 and
                         r["best"] in (p, q) and not r["incomplete"])
        if not samples:
            continue
        x, y = np.array(samples).T
        bx.plot(x, y, "o-", c=COLORS[p], label=f"{p} − {q}", markersize=5)
        for i in np.flatnonzero(y[1:]*y[:-1] < 0):
            root = x[i]-y[i]*(x[i+1]-x[i])/(y[i+1]-y[i])
            bx.axvline(root, color=COLORS[p], ls=":", lw=1.2)
            bx.text(root, -.011, f" {root:.3f}", color=COLORS[p])
            print(p, q, "linear crossing", root)
    bx.set(xlabel="A fraction, f", ylabel=r"Pairwise $\Delta F/(n k_B T)$", ylim=(-.013, .013))
    bx.set_title(r"B    Ordered-phase crossings at $\chi N=20$")
    bx.legend(loc="lower right", bbox_to_anchor=(1.01, 1.04), ncol=3, columnspacing=.9)
    bx.axhline(0, color=INK, lw=1)
    bx.grid(axis="y", color="#e1e9ee")
    fig.savefig(out/"phase_map.png", dpi=170)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("output/gallery"))
    ap.add_argument("--scan", type=Path, default=ROOT/"data/scan")
    ap.add_argument("--refined", type=Path, default=ROOT/"data/refined")
    ap.add_argument("--only", choices=["plate", "map"])
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if args.only != "map":
        plate(args.out)
    if args.only != "plate":
        comparison(args.scan, args.refined, args.out)
