"""Periodic SCFT for an incompressible Gaussian diblock, in Rg units.

The full-grid FFT backend is the reference. The orbit backend applies the
same spectral diffusion kernel to symmetry-equivalent sets of mesh points.
"""
from argparse import ArgumentParser
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations, product
from pathlib import Path

import numpy as np

# Example composition and cell edge, not a phase assignment.
CASES = {"LAM": (.50, 4.0), "HEX": (.30, 4.4),
         "BCC": (.22, 4.8), "G": (.36, 9.2)}


def geometry(phase, n):
    if phase not in CASES or n < 8 or n % 4:
        raise ValueError("choose LAM, HEX, BCC or G and n >= 8 divisible by 4")
    if phase == "LAM":
        return (n,), (1.,)
    if phase == "HEX":
        return (n, 2*n), (1., np.sqrt(3))
    return (n, n, n), (1., 1., 1.)


def motif(phase, xyz):
    """Leading harmonics, in fractional coordinates (not equilibrium densities)."""
    angles = [2*np.pi*t for t in xyz]
    if phase == "LAM":
        return np.cos(angles[0])
    if phase == "HEX":
        x, y = angles
        return np.cos(2*y) + 2*np.cos(x)*np.cos(y)
    x, y, z = angles
    if phase == "BCC":
        a, b, c = np.cos(angles)
        return a*b + b*c + c*a
    # Squaring exchanges the two labyrinths under inversion.
    g = np.sin(x)*np.cos(y) + np.sin(y)*np.cos(z) + np.sin(z)*np.cos(x)
    return g**2 - .75


@lru_cache(None)
def cubic_group(phase):
    """Signed permutations and translations preserving the seed.

    Harmonics have |h_i| <= 2. Equality on an 8^3 grid is sufficient
    to identify these trigonometric polynomials without aliasing.
    """
    xyz = np.indices((8,)*3)/8
    base = motif(phase, xyz)
    # Screen using a few points; check every survivor on the full test mesh.
    sample = xyz.reshape(3, -1)[:, [11, 93, 158, 209, 231, 386]]
    target = motif(phase, sample)
    ops = []
    for perm in permutations(range(3)):
        for signs in product((-1, 1), repeat=3):
            for shift in product(range(4), repeat=3):
                trial = [s*sample[j]+t/4 for j, s, t in zip(perm, signs, shift)]
                if np.max(abs(motif(phase, trial)-target)) > 1e-10:
                    continue
                moved = [s*xyz[j]+t/4 for j, s, t in zip(perm, signs, shift)]
                if np.max(abs(motif(phase, moved)-base)) < 1e-10:
                    ops.append((perm, signs, shift))
    if len(ops) != 96:
        raise RuntimeError("unexpected multiplicity for " + phase)
    return ops


@lru_cache(16)
def grid(phase, n):
    shape, ratios = geometry(phase, n)
    idx = np.indices(shape)
    wave = motif(phase, [i/m for i, m in zip(idx, shape)])
    k2 = np.zeros(shape)
    for axis, (m, r) in enumerate(zip(shape, ratios)):
        v = 2*np.pi*np.fft.fftfreq(m, d=r/m)
        k2 += (v**2).reshape((1,)*axis+(m,)+(1,)*(len(shape)-axis-1))
    # Give each point the smallest flat index in its symmetry orbit.
    label = np.arange(wave.size).reshape(shape)
    if phase in ("G", "BCC"):
        for perm, signs, shift in cubic_group(phase):
            moved = [(s*idx[j]+t*(n//4)) % n for j, s, t in zip(perm, signs, shift)]
            np.minimum(label, np.ravel_multi_index(moved, shape), out=label)
    else:
        for signs in product((-1, 1), repeat=len(shape)):
            for shift in ([0, 1] if phase == "HEX" else [0]):
                moved = [(s*i+shift*(m//2)) % m for i, s, m in zip(idx, signs, shape)]
                np.minimum(label, np.ravel_multi_index(moved, shape), out=label)
    reps, ids, counts = np.unique(label.ravel(), return_inverse=True, return_counts=True)
    return wave/wave.std(), k2, reps, ids.reshape(shape), counts/counts.sum()


def reduced_matrix(multiplier, reps, ids):
    """Sum periodic convolution weights over source orbits at each target."""
    kernel = np.fft.ifftn(multiplier).real
    axes = tuple(range(ids.ndim))
    mat = np.empty((len(reps), len(reps)))
    for j, rep in enumerate(reps):
        offset = np.unravel_index(rep, ids.shape)
        row = np.roll(kernel, offset, axis=axes)  # kernel is even
        mat[j] = np.bincount(ids.ravel(), weights=row.ravel())
    return mat


class Cell:
    def __init__(self, phase, edge, n, ns, f, backend="orbit"):
        if (not np.isfinite(edge) or edge <= 0 or ns < 2 or not 0 < f < 1
                or abs(round(f*ns)-f*ns) > 1e-9 or not 0 < round(f*ns) < ns):
            raise ValueError("positive edge and an internal integer f*ns required")
        wave, k2, reps, ids, weights = grid(phase, n)
        self.shape = wave.shape
        self.ns, self.na = ns, round(f*ns)
        k2 = k2/edge**2
        self.backend = backend
        if backend == "fft":
            self.ids = np.arange(wave.size).reshape(wave.shape)
            self.reps = np.arange(wave.size)
            self.weights = np.full(wave.size, 1/wave.size)
            self.diff = np.exp(-k2/ns)
            self.pre = 1 + .4*k2/(1+.4*k2/ns)
        elif backend == "orbit":
            self.ids, self.reps, self.weights = ids, reps, weights
            self.diff = reduced_matrix(np.exp(-k2/ns), reps, ids)
            self.pre = reduced_matrix(1 + .4*k2/(1+.4*k2/ns), reps, ids)
        else:
            raise ValueError("backend must be fft or orbit")
        self.seed = wave.ravel()[self.reps]

    def apply(self, op, a):
        if self.backend == "fft":
            return np.fft.ifftn(op*np.fft.fftn(a.reshape(self.shape))).real.ravel()
        return np.dot(op, a)

    def propagate(self, p, u):
        """Both directions, with one shared contour index."""
        ns, na = self.ns, self.na
        half = np.exp(-np.array([p-u, p+u])/(2*ns))
        q = np.ones((ns+1, p.size))
        for i in range(ns):
            v = half[int(i >= na)]
            q[i+1] = v*self.apply(self.diff, v*q[i])
        Q = np.sum(q[-1]*self.weights)
        if not np.isfinite(Q) or Q <= 0:
            raise FloatingPointError("invalid single-chain partition function")
        back = np.ones_like(p)
        for i in range(ns-1, -1, -1):
            v = half[int(i >= na)]
            back = v*self.apply(self.diff, v*back)
            q[i] *= back
        cuts = np.sum(q*self.weights, axis=1)
        intervals = (q[1:]+q[:-1])/(2*ns*Q)
        return intervals[:na].sum(0), intervals[na:].sum(0), Q, max(abs(cuts/Q-1))


@dataclass
class State:
    phase: str
    chi_n: float
    f: float
    edge: float
    ns: int
    a: np.ndarray
    b: np.ndarray
    p: np.ndarray
    u: np.ndarray
    energy: float
    history: np.ndarray
    cut_error: float
    overlap: float

    @property
    def delta(self):
        return self.energy-self.chi_n*self.f*(1-self.f)

    @property
    def status(self):
        if np.ptp(self.a) < 1e-3:
            return "uniform"
        return "ordered" if self.overlap > .55 else "changed"


def solve(phase, chi_n=20., f=None, edge=None, n=16, ns=100,
          tol=1e-7, max_iter=350, mix=.5, depth=28, seed=4.,
          backend="orbit", start=None):
    """Use a cosine-like seed or continue the fields from a nearby state."""
    f0, edge0 = CASES[phase]
    f = f0 if f is None else f
    edge = edge0 if edge is None else edge
    if not (0 <= chi_n < np.inf and max_iter > 0 and 0 < mix <= 1
            and depth >= 0 and tol > 0):
        raise ValueError("invalid iteration parameters")
    cell = Cell(phase, edge, n, ns, f, backend)
    weight = cell.weights
    if start is None:
        u = chi_n*(f-.5) + seed*cell.seed
        p = .5*abs(u)
    else:
        if start.a.shape != cell.shape or start.phase != phase:
            raise ValueError("continuation requires the same phase and mesh")
        p, u = [field.ravel()[cell.reps] for field in (start.p, start.u)]
        u = u + chi_n*(f-.5) - np.sum(weight*u)
    y = np.concatenate([p-np.sum(weight*p), u])
    scale = np.sqrt(np.tile(weight, 2))
    history, fields, residuals = [], [], []
    for it in range(max_iter):
        p, u = np.split(y, 2)
        a, b, Q, cut = cell.propagate(p, u)
        inc, exchange = a+b-1, chi_n*(a-b)/2-u
        history.append([abs(inc).max(), abs(exchange).max()])
        if max(history[-1]) < tol:
            energy = -np.log(Q)+np.sum(weight*(chi_n*a*b-(p-u)*a-(p+u)*b))
            amp = np.sqrt(np.sum(weight*(a-f)**2))
            overlap = np.sum(weight*(a-f)*cell.seed)/max(amp, 1e-14)
            return State(phase, chi_n, f, edge, ns, *(t[cell.ids] for t in (a, b, p, u)),
                         energy, np.array(history), cut, overlap)
        r = np.concatenate([cell.apply(cell.pre, inc), exchange - chi_n*(a-b)*inc/2])
        fields.append(y)
        residuals.append(r)
        if len(fields) > depth+1:
            fields.pop(0)
            residuals.pop(0)
        trial = y + mix*r
        if depth and it >= (2 if start is not None else 12):
            dy = np.diff(fields, axis=0).T
            dr = np.diff(residuals, axis=0).T
            coeff = np.linalg.lstsq(scale[:, None]*dr, scale*r, rcond=1e-10)[0]
            trial -= np.einsum("ij,j->i", dy+mix*dr, coeff)
        trial[:p.size] -= np.sum(weight*trial[:p.size])
        y = trial
    raise RuntimeError(f"{phase}: did not converge: {history[-1]}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=CASES)
    parser.add_argument("--backend", choices=["fft", "orbit"], default="orbit")
    parser.add_argument("--edge", type=float)
    parser.add_argument("--f", type=float)
    parser.add_argument("--out", type=Path)
    for key, val in dict(chi_n=20., n=16, ns=100, tol=1e-7, seed=4.,
                         max_iter=350, mix=.5, depth=28).items():
        parser.add_argument("--"+key.replace("_", "-"), type=type(val), default=val)
    args = vars(parser.parse_args())
    out = args.pop("out")
    s = solve(**args)
    print(f"{s.phase} {s.status}  f={s.f:g} X={s.chi_n:g} edge={s.edge:g} shape={s.a.shape}")
    print(f"F={s.energy:.9f} dF={s.delta:+.9f} overlap={s.overlap:.4f} range={np.ptp(s.a):.5f}")
    print(f"iterations={len(s.history)} residual={s.history[-1].max():.2e} cut={s.cut_error:.2e}")
    if out:
        out.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out, **vars(s))
