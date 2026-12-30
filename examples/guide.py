"""Rebuild the Chinese teaching diagrams, or explore contour cuts with --interactive."""
import argparse
import csv
from pathlib import Path
import re
from zipfile import ZipFile

import numpy as np
import matplotlib
from matplotlib import font_manager
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Circle
from matplotlib.path import Path as LinePath

if __package__:
    from .lamella import solve, propagators
else:
    from lamella import solve, propagators

ROOT = Path(__file__).resolve().parents[1]
A, B, INK, MUTED = "#007975", "#C8531F", "#162F48", "#456078"
PURPLE, BORDER, PALE = "#6952AA", "#CEDDE3", "#EFF5F8"
TEAL, PEACH = "#E4F5F1", "#FFF0E5"
W = 1200


def chinese_font():
    available = {f.name for f in font_manager.fontManager.ttflist}
    for font in ["Noto Sans CJK SC", "Source Han Sans SC", "Microsoft YaHei",
                 "Hiragino Sans GB", "PingFang SC", "WenQuanYi Zen Hei", "SimHei"]:
        if font in available:
            return font
    raise SystemExit("Install a Simplified Chinese font such as Noto Sans CJK SC first.")


def canvas(height, number, title, topic):
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(W/100, height/100), dpi=100)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, W), ylim=(height, 0))
    ax.axis("off")
    label(ax, 36, 43, number, 19, A, bold=True)
    label(ax, 98, 43, title, 21, bold=True)
    label(ax, 1162, 43, topic, 12, MUTED, "right")
    ax.plot([36, 1164], [79, 79], color=BORDER, lw=1)
    return fig, ax


def label(ax, x, y, s, size=14, color=INK, align="left", bold=False):
    return ax.text(x, y, s, fontsize=size, va="center", ha=align, color=color,
                   weight="bold" if bold else "normal", zorder=5)


def rect(ax, x, y, w, h, color=PALE):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=12",
                                facecolor=color, linewidth=0))


def arrow(ax, *points, color=MUTED):
    ax.add_patch(FancyArrowPatch(path=LinePath(points), arrowstyle="-|>",
                                linewidth=1.9, color=color, mutation_scale=16))


def sub(fig, x, y, w, h):
    height = fig.get_figheight()*100
    ax = fig.add_axes([x/W, 1-(y+h)/height, w/W, h/height])
    ax.spines[["right", "top"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(BORDER)
    ax.tick_params(length=0, pad=6, labelsize=11, colors=MUTED)
    ax.grid(axis="y", lw=.8, color=PALE)
    ax.set_axisbelow(True)
    return ax


def weights(sol):
    q, back, _ = propagators(sol.p-sol.u, sol.p+sol.u, 3.7, 100, .5)
    Q = q[-1].mean()
    return q, back, q*back/Q


def chain(interactive=False):
    """Use the same periodic solution for both static and interactive plots."""
    fig, ax = canvas(655 if interactive else 580, "02", "链的两端如何决定一个链段的位置？",
                     r"LAM    $f=0.5$    $\chi N=15$    $D/R_g=3.7$")
    q, back, ratio = weights(solve(length=3.7))
    xs = np.linspace(86, 1114, 41)
    for i, x in enumerate(xs):
        c = A if i < 20 else B if i > 20 else INK
        if i:
            ax.plot([xs[i-1], x], [168, 168], color=A if i <= 20 else B, lw=3)
        ax.add_patch(Circle((x, 168), 8.5, fc=c, zorder=3))
    label(ax, 86, 204, "A 端   s = 0", 13, A)
    label(ax, 1114, 204, "B 端   s = 1", 13, B, "right")
    label(ax, 600, 204, "接点   f = 0.5", 13, INK, "center")
    label(ax, 218, 106, r"从 A 端正向传播  $q$", 13, A, "center")
    label(ax, 975, 106, r"从 B 端反向传播  $q^\dagger$", 13, B, "center")
    forward = FancyArrowPatch((86, 130), (590, 130), arrowstyle="-|>", mutation_scale=18, lw=2, color=A)
    reverse = FancyArrowPatch((1114, 130), (610, 130), arrowstyle="-|>", mutation_scale=18, lw=2, color=B)
    ax.add_patch(forward)
    ax.add_patch(reverse)
    ring = Circle((600, 168), 15, ec=PURPLE, fc="none", lw=2, zorder=4)
    ax.add_patch(ring)
    caption = label(ax, 600, 253, "", 15, PURPLE, "center", True)
    x = np.linspace(0, 1, q.shape[1]+1)
    curves = []
    for j, (name, col) in enumerate([(r"$q(x,s)$", A), (r"$q^\dagger(x,s)$", B),
                                      (r"$q(x,s)\,q^\dagger(x,s)/Q$", PURPLE)]):
        left = 72+391*j
        axis = sub(fig, left, 315, 302, 151)
        axis.set_title(name, color=col, size=15, pad=9)
        axis.set(xlim=(0, 1), xticks=[0, .25, .5, .75, 1], xlabel=r"$x/D$")
        for loc in [.25, .75]:
            axis.axvline(loc, lw=1, ls="--", color="#9DB4C4")
        if j == 2:
            axis.set_ylim(0, 2.5)
            axis.axhline(1, lw=1, color=MUTED, ls=":")
        curves.append(axis.plot(x, np.zeros_like(x), lw=2.9, color=col)[0])
        if j < 2:
            label(ax, 404+391*j, 385, "×" if j == 0 else "→", 21, MUTED, "center")
    label(ax, 600, 550, "竖虚线标出两个 A/B 界面。右图是相对均匀分布的倍数，空间平均为 1。", 14, INK, "center")

    def update(i):
        i = int(i)
        pos = 86+(1114-86)*i/100
        ring.center = (pos, 168)
        forward.set_positions((86, 130), (pos, 130))
        reverse.set_positions((1114, 130), (pos, 130))
        forward.set_visible(i > 1)
        reverse.set_visible(i < 99)
        caption.set_text(f"选定 s = {i/100:.2f}   ·   在同一空间位置相乘，再除以 Q")
        for j, val in enumerate((q[i], back[i], ratio[i])):
            curves[j].set_ydata(np.r_[val, val[0]])
            if j < 2:
                curves[j].axes.set_ylim(0, 1.12*max(val))
        fig.canvas.draw_idle()

    update(50)
    if interactive:
        from matplotlib.widgets import Slider
        slider = Slider(fig.add_axes([.18, .052, .65, .032]), "链段编号", 0, 100,
                        valinit=50, valstep=1, color=PURPLE)
        slider.on_changed(update)
        fig.contour_slider = slider
    return fig


def cycle():
    fig, ax = canvas(530, "03", "怎样知道场和密度已经自洽？", "一次迭代  /  固定晶胞")
    sol = solve(length=3.7)
    x = np.linspace(0, 1, len(sol.a)+1)
    q, back, _ = weights(sol)
    cards = [(r"给定势场", "低势区更有利于相应链段", [sol.p-sol.u, sol.p+sol.u], [r"$w_A$",r"$w_B$"]),
             ("沿链传播", "从两端算到同一个链段", [q[50], back[50]], [r"$q$",r"$q^\dagger$"]),
             ("累加链段密度", "沿 A、B 两段分别积分", [sol.a, sol.b], [r"$\phi_A$", r"$\phi_B$"])]
    for j, (title, hint, vals, names) in enumerate(cards):
        left = 35+290*j
        label(ax, left+118, 124, title, 16, INK, "center", True)
        label(ax, left+118, 162, hint, 12, MUTED, "center")
        panel = sub(fig, left, 199, 232, 105)
        panel.set(xticks=[], yticks=[], xlim=(0, 1))
        for val, col, name in zip(vals, (A, B), names):
            panel.plot(x, np.r_[val, val[0]], color=col, lw=2.6, label=name)
        panel.legend(loc="upper center", bbox_to_anchor=(.5, .02), ncol=2, frameon=False,
                     handlelength=1.3, columnspacing=1.2, fontsize=13)
        arrow(ax, (left+241, 245), (left+278, 245))
    rect(ax, 904, 116, 258, 231)
    label(ax, 1033, 152, "检查两类残差", 16, INK, "center", True)
    label(ax, 1033, 197, "每处是否填满？", 13, MUTED, "center")
    label(ax, 1033, 230, r"$\phi_A+\phi_B-1$", 15, PURPLE, "center")
    label(ax, 1033, 275, "势差是否匹配？", 13, MUTED, "center")
    label(ax, 1033, 310, r"$\chi N\,(\phi_A-\phi_B)/2-u$", 14, PURPLE, "center")
    arrow(ax, (945, 348), (945, 392), (152, 392), (152, 350), color=B)
    ax.text(531, 392, "  未达标，修正压力场和交换场后再算  ", ha="center", va="center",
            fontsize=14, color=B, bbox=dict(fc="white", ec="none"))
    arrow(ax, (1088, 347), (1088, 438), color=A)
    rect(ax, 35, 446, 1127, 60, TEAL)
    label(ax, 598, 476, "两项都达标，记录这个解的自由能。继续优化晶胞，再比较其他候选相。", 15, A, "center", True)
    return fig


def files():
    fig, ax = canvas(575, "04", "一次 PSCF 计算要读写哪些文件？", "Fortran PSCF   /   diblock/lam/iterate")
    with ZipFile(ROOT/"data/pscf/results.zip") as archive:
        folder = "upstream/diblock/lam/iterate/"
        log = archive.read(folder+"log").decode()
        lines = archive.read(folder+"out/out").decode().splitlines()
    residuals = [float(v) for v in re.findall(r"100xStress\) residuals\s*=\s*(\S+)", log)]
    lines = [x.strip() for x in lines]

    def value(name):
        return float(lines[lines.index(name)+1])

    assert len(residuals) == value("iterations")+1 and residuals[-1] == value("final_error")
    for x, t in [(38, "输入"), (404, "求解"), (817, "输出")]:
        label(ax, x, 119, t, 16, bold=True)
    for y, name, hint in [(155, "param", "链组成、作用强度、网格和容限"),
                          (302, "in.omega", "给出一组初始化学势场")]:
        rect(ax, 38, y, 302, 116, TEAL)
        label(ax, 58, y+36, name, 17, A, bold=True)
        label(ax, 58, y+80, hint, 12)
        arrow(ax, (342, y+58), (391, y+58))
    rect(ax, 404, 155, 349, 263)
    label(ax, 578, 192, "pscf < param > log", 16, INK, "center", True)
    label(ax, 578, 230, "同时调整场和层状周期", 13, MUTED, "center")
    plot = sub(fig, 452, 267, 254, 91)
    plot.semilogy(np.arange(len(residuals)), residuals, "o-", color=PURPLE, lw=1.7, ms=3)
    plot.axhline(value("error_max"), color=B, ls="--")
    plot.set(xticks=[0,5,10,15], yticks=[1, 1e-4, 1e-8], xlim=(0, 15))
    plot.set_yticks([1, 1e-4, 1e-8], [r"$10^{0}$", r"$10^{-4}$", r"$10^{-8}$"])
    plot.tick_params(labelsize=9, pad=3)
    label(ax, 578, 396, "综合残差随迭代次数的变化", 11, MUTED, "center")
    for j, (name, hint) in enumerate([("out/out", "自由能、胞长、最终残差"),
                                      ("out/rho", "密度的对称基系数"),
                                      ("out/omega", "收敛的场，可供下一次计算")]):
        y = 150+j*96
        rect(ax, 817, y, 345, 83, PEACH if not j else PALE)
        label(ax, 836, y+25, name, 15, B if not j else INK, bold=True)
        label(ax, 836, y+58, hint, 12)
        arrow(ax, (756, y+42), (805, y+42))
    label(ax, 39, 469, "本例核对", 14, PURPLE, bold=True)
    label(ax, 180, 469, f"第 {int(value('iterations'))} 次迭代的残差为 "
          +r"$%.2f\times10^{-10}$" % (residuals[-1]*1e10)+r"，已低于 $10^{-8}$。", 14)
    label(ax, 180, 523, f"相对均相的自由能   {value('f_Helmholtz'):.6f} − {value('f_homo'):.6f}"
          +f" = {value('f_Helmholtz')-value('f_homo'):.6f}", 15, INK, bold=True)
    return fig


def selection():
    fig, ax = canvas(555, "05", "从一个晶胞到一条相界", r"Python SCFT   /   $\chi N=20$")
    with (ROOT/"data/refined/trials.csv").open() as f:
        trials = list(csv.DictReader(f))
    with (ROOT/"data/refined/phases.csv").open() as f:
        rows = list(csv.DictReader(f))
    row, = [r for r in rows if float(r["f"]) == .36]
    phases = ["G", "HEX", "LAM", "BCC"]
    colors = [B, A, PURPLE, "#4F6EC0"]
    for i, (name, detail) in enumerate([("优化每个晶胞", "固定 f = 0.36，先看 G 分支"),
                                        ("比较最低自由能", "同一组成，比各相高出 G 多少"),
                                        ("改变组成找交叉", "比较 G 与 HEX 的能差")]):
        label(ax, 201+395*i, 126, name, 16, INK, "center", True)
        label(ax, 201+395*i, 165, detail, 12, MUTED, "center")
    for x in (375, 770):
        arrow(ax, (x, 128), (x+41, 128))
    vals = sorted((float(r["edge"]), float(r["delta"])) for r in trials
                  if r["phase"]=="G" and float(r["f"])==.36 and r["status"]=="ordered")
    x, y = np.array(vals).T
    p = sub(fig, 101, 227, 252, 158)
    p.plot(x, y, "o-", color=B, ms=6, lw=2)
    p.scatter(x[y.argmin()], y.min(), s=140, facecolor="none", edgecolor=INK)
    p.set(xticks=[8.5, 9, 9.5, 10], xlabel=r"$a/R_g$", ylim=(-.678, -.644))
    p.set_title(r"$\mathcal{F}_G - \mathcal{F}_{\rm DIS}$", loc="left", fontsize=12, color=INK)
    p = sub(fig, 474, 227, 259, 158)
    gaps = [float(row[k])-float(row["G"]) for k in phases]
    p.barh(phases, gaps, color=colors, height=.53)
    p.invert_yaxis()
    p.set_xticks([0, .03, .06, .09])
    p.set_xlim(0, .11)
    p.set_title(r"$\mathcal{F}_P - \mathcal{F}_G$", loc="left", fontsize=12, color=INK)
    for j, delta in enumerate(gaps):
        p.text(delta+.002, j, f"{delta:.4f}", va="center", color=INK, fontsize=11)
    p = sub(fig, 881, 227, 263, 158)
    x, y = np.array([(float(r["f"]), float(r["G"])-float(r["HEX"])) for r in rows
                     if .33 <= float(r["f"]) <= .35]).T
    i, = np.flatnonzero(y[:-1]*y[1:] < 0)
    cross = x[i]-y[i]*(x[i+1]-x[i])/(y[i+1]-y[i])
    p.axhline(0, color=MUTED, lw=1)
    p.plot(x, y, "o-", lw=2, color=PURPLE)
    p.axvline(cross, color=PURPLE, ls="--", lw=1.3)
    p.set(xticks=[.33,.34,.35], xlabel="f", yticks=[-.004,-.002,0,.002])
    p.set_title(r"$\mathcal{F}_G - \mathcal{F}_{\rm HEX}$",
                loc="left", fontsize=12, color=INK)
    for j, desc in enumerate([r"$a/R_g\approx %.2f$" % float(row["G_edge"]),
                              "G 在四个有序相中最低", r"$f\approx %.4f$" % cross]):
        rect(ax, 35+395*j, 466, 339, 61, TEAL)
        label(ax, 204+395*j, 497, desc, 14, A, "center", True)
    return fig


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--interactive", action="store_true", help="explore the chain with a slider")
    ap.add_argument("--out", type=Path, default=ROOT/"figures/guide")
    options = ap.parse_args()
    if not options.interactive:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": [chinese_font(), "DejaVu Sans"], "axes.unicode_minus": False})
    if options.interactive:
        viewer = chain(True)
        plt.show()
    else:
        options.out.mkdir(parents=True, exist_ok=True)
        for draw in [chain, cycle, files, selection]:
            fig = draw()
            fig.savefig(options.out/(draw.__name__+".png"), dpi=170)
            plt.close(fig)
