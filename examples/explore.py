"""Interactive slice and isosurface viewer. Run on a desktop with Matplotlib."""
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.widgets import RadioButtons, Slider
import numpy as np

if __package__:
    from .morphology import render
else:
    from morphology import render


def main():
    root = Path(__file__).resolve().parents[1]/"data/fields"
    fields = {}
    for phase in ("BCC", "HEX", "G"):
        with np.load(root/(phase+".npz")) as data:
            fields[phase] = data["a"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 6.4))
    fig.subplots_adjust(bottom=.32, top=.91)
    radio = RadioButtons(fig.add_axes([.09, .055, .13, .18]), ["BCC", "HEX", "G"], active=2)
    z = Slider(fig.add_axes([.38, .20, .49, .03]), "z index", 0, 31, valinit=4, valstep=1)
    iso = Slider(fig.add_axes([.38, .13, .49, .03]), "A level", .2, .8, valinit=.50, valstep=.025)
    angle = Slider(fig.add_axes([.38, .06, .49, .03]), "Azimuth", -180, 180, valinit=-65, valstep=5)
    ax.axis("off")
    im = ax.imshow(np.ones((200, 200, 3)))
    cache = [None]

    def refresh(_=None):
        phase = radio.value_selected
        a = fields[phase]
        key = (phase, iso.val, angle.val)
        if cache[0] != key:
            im.set_data(render(a, phase, level=iso.val, az=angle.val, pixels=200))
            cache[0] = key
        ax.set_title(f"{phase}    f = {a.mean():.2f}    chi N = 20")
        bx.clear()
        cut = a if phase == "HEX" else a[:, :, int(z.val)]
        h = np.sqrt(3) if phase == "HEX" else 1.
        bx.imshow(cut.T, vmin=0, vmax=1, origin="lower", extent=(0, 1, 0, h), cmap="viridis")
        if cut.min() < iso.val < cut.max():
            bx.contour(cut.T, levels=[iso.val], origin="lower", extent=(0, 1, 0, h), colors="w")
        bx.set(xlabel="x/a", ylabel="y/a", title="Uniform along z" if phase=="HEX"
               else f"Slice at z/a = {z.val/32:.3f}")
        fig.canvas.draw_idle()

    radio.on_clicked(refresh)
    for widget in (angle, z, iso):
        widget.on_changed(refresh)
    refresh()
    plt.show()


if __name__ == "__main__":
    main()
