"""Connected components and orthographic rendering of converged density grids."""
from collections import deque
from itertools import product

import numpy as np


def components(mask):
    """Face-neighbour periodic components. Return (size, winding rank) pairs.

    Lift a spanning tree to the infinite lattice. An already-visited vertex
    may be reached with a different image offset, giving a winding cycle.
    """
    seen = np.zeros(mask.shape, bool)
    image = np.zeros(mask.shape+(mask.ndim,), int)
    directions = np.vstack((np.eye(mask.ndim, dtype=int), -np.eye(mask.ndim, dtype=int)))
    shape = np.array(mask.shape)
    parts = []
    for seed in zip(*np.nonzero(mask)):
        if seen[seed]:
            continue
        queue = deque([seed])
        seen[seed] = True
        cycles = set()
        count = 0
        while queue:
            p = queue.popleft()
            count += 1
            for d in directions:
                shift, index = np.divmod(d+p, shape)
                q = tuple(index)
                if not mask[q]:
                    continue
                offset = image[p]+shift
                if seen[q]:
                    if np.any(offset != image[q]):
                        cycles.add(tuple(offset-image[q]))
                else:
                    image[q] = offset
                    seen[q] = True
                    queue.append(q)
        parts.append((count, int(np.linalg.matrix_rank(list(cycles))) if cycles else 0))
    return sorted(parts, reverse=True)


def interpolate(a, factor=3):
    """Periodic Fourier interpolation for display only, splitting Nyquist modes."""
    for axis, n in enumerate(a.shape):
        coef = np.fft.rfft(a, axis=axis)
        if n % 2 == 0:
            sl = [slice(None)]*a.ndim
            sl[axis] = -1
            coef[tuple(sl)] *= .5
        a = np.fft.irfft(coef, n=n*factor, axis=axis)*factor
    return a


def sample(volume, coords):
    idx = np.floor(coords).astype(int)
    frac = coords-idx
    result = np.zeros(len(idx))
    for corner in product([0, 1], repeat=3):
        weights = np.prod(np.where(corner, frac, 1-frac), axis=1)
        result += weights*volume[tuple(((idx+corner) % volume.shape).T)]
    return result


def render(density, phase, level=.5, pixels=480, az=-65, el=24):
    """Ray-cast a thresholded periodic volume, capping faces at the box.

    HEX is translationally invariant along z. BCC shows 2x2x2 cells.
    Colour distinguishes the signs of the G seed only AFTER ray intersection.
    """
    field = interpolate(density, 3)
    if phase == "HEX":
        field = field[:, :, None]
        box = np.array([3, 2*np.sqrt(3), 2.35])
        copies = np.array([3, 2, 1])
    else:
        box = np.ones(3)
        copies = 2 if phase == "BCC" else 1
    box = box/max(box)
    spatial = np.array(field.shape)*copies/box
    az, el = np.deg2rad([az, el])
    eye = np.array([np.cos(az)*np.cos(el), np.sin(az)*np.cos(el), np.sin(el)])
    right = np.array([-np.sin(az), np.cos(az), 0.])
    up = np.cross(eye, right)
    width = 1.05*max(abs(right)@box, abs(up)@box)
    x = np.linspace(-width/2, width/2, pixels)
    origins = (x[None, :, None]*right-x[:, None, None]*up+box/2).reshape(-1, 3)
    eye = np.where(abs(eye)<1e-9, 1e-9, eye)
    t0, t1 = (origins-box)/eye, origins/eye
    entry = np.minimum(t0, t1)
    near, far = entry.max(axis=1), np.maximum(t0, t1).min(axis=1)
    active = np.flatnonzero(near < far)
    step = .7/max(spatial)
    t = near.copy()
    found = np.zeros(len(t), bool)
    while len(active):
        pos = (origins[active]-t[active, None]*eye)*spatial
        idx = tuple((np.rint(pos).astype(int) % field.shape).T)
        vals = field[idx]
        hit = vals >= level
        close = abs(vals-level) < .12
        hit[close] = sample(field, pos[close]) >= level
        found[active[hit]] = True
        active = active[~hit]
        t[active] += step
        active = active[t[active] <= far[active]]

    # Refine the first crossing, then shade it using the true density gradient.
    ind = np.flatnonzero(found)
    base, distance = origins[ind], t[ind]
    lo = np.maximum(near[ind], distance-2*step)
    hi = np.minimum(far[ind], distance)
    for _ in range(6):
        mid = (lo+hi)/2
        inside = sample(field, (base-mid[:, None]*eye)*spatial) >= level
        lo, hi = np.where(inside, lo, mid), np.where(inside, mid, hi)
    coord = (base-hi[:, None]*eye)*spatial
    normal = np.stack([sample(np.roll(field, 1, i)-np.roll(field, -1, i), coord)
                       for i in range(3)], axis=-1)*spatial
    normal /= np.maximum(np.linalg.norm(normal, axis=1, keepdims=True), 1e-10)
    caps = hi-near[ind] < step*.06
    normal[caps] = (np.eye(3)[entry[ind[caps]].argmax(1)]*np.sign(eye))
    light = .72*eye + .56*up - .42*right
    diffuse = np.clip(np.sum(normal*light, axis=1), 0, 1)
    spec = np.clip(np.sum(normal*(light+eye), axis=1)/np.linalg.norm(light+eye), 0, 1)**24
    lum = (.37+.69*diffuse)*np.exp(-.34*(hi-near[ind]))
    colors = np.broadcast_to([.045, .60, .66], normal.shape).copy()
    if phase == "G":
        a, b, c = (coord/field.shape*2*np.pi).T
        signed = np.sin(a)*np.cos(b)+np.sin(b)*np.cos(c)+np.sin(c)*np.cos(a)
        colors[signed < 0] = [.99, .48, .18]
    colors[caps] = colors[caps]*.67+.33
    image = np.ones_like(origins)
    image[ind] = np.clip(colors*lum[:, None]+.25*spec[:, None], 0, 1)
    return image.reshape(pixels, pixels, 3)
