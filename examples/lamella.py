"""1D periodic SCFT for one AB melt. Run python examples/lamella.py --help."""
from argparse import ArgumentParser
from dataclasses import dataclass
from pathlib import Path

import numpy as np


def propagators(wa, wb, length, ns, f):
    """Return both chain weights at the same contour indices and the junction.

    ns is the total number of intervals. Both propagators use the same
    physical contour index, even though one is constructed in reverse.
    """
    na = round(f * ns)
    if not 0 < na < ns or abs(f*ns-na) > 1e-10:
        raise ValueError("choose ns so that f*ns is an integer in (0,ns)")
    nx = len(wa)
    k = 2*np.pi*np.fft.rfftfreq(nx, d=length/nx)
    diffusion = np.exp(-k**2/ns)
    half = np.exp(-np.stack([wa, wb])/(2*ns))

    def step(q, i):
        v = half[0 if i < na else 1]
        return v*np.fft.irfft(diffusion*np.fft.rfft(v*q), n=nx)

    q = np.ones((ns+1, nx))
    back = np.ones_like(q)
    for i in range(ns):
        q[i+1] = step(q[i], i)
    for i in range(ns-1, -1, -1):
        back[i] = step(back[i+1], i)

    return q, back, na


def propagate(wa, wb, length, ns, f):
    """Return phi_A, phi_B, Q and all contour cuts <q qdagger>."""
    q, back, na = propagators(wa, wb, length, ns, f)
    Q = q[-1].mean()
    if not np.isfinite(Q) or Q <= 0:
        raise FloatingPointError("invalid Q, reduce the step or refine the grid")
    product = q*back
    # Each interval gives half its weight to each endpoint.
    interval = (product[1:]+product[:-1])/(2*ns*Q)
    return interval[:na].sum(0), interval[na:].sum(0), Q, product.mean(1)


@dataclass
class Solution:
    x: np.ndarray
    a: np.ndarray
    b: np.ndarray
    p: np.ndarray
    u: np.ndarray
    energy: float
    history: np.ndarray
    cut_error: float


def solve(chi_n=15., length=3.6, nx=64, ns=100, f=0.5, seed=4.,
          tol=1e-8, max_iter=1500, depth=8, mix=0.12):
    """Solve for p=(wA+wB)/2, u=(wB-wA)/2. A zero seed selects DIS."""
    if not (length > 0 and nx >= 4 and ns >= 2 and 0 < f < 1
            and chi_n >= 0 and 0 < mix <= 1 and depth >= 0 and tol > 0
            and max_iter > 0):
        raise ValueError("invalid physical or solver parameters")
    x = length*np.arange(nx)/nx
    initial = chi_n*(f-0.5) + seed*np.cos(2*np.pi*x/length)
    y = np.r_[np.zeros(nx), initial]
    history, fields, residuals = [], [], []
    for it in range(max_iter):
        p, u = np.split(y, 2)
        wa, wb = p-u, p+u
        a, b, Q, cuts = propagate(wa, wb, length, ns, f)
        inc = a+b-1
        exchange = chi_n*(a-b)/2-u
        history.append([np.max(abs(inc)), np.max(abs(exchange))])
        if not np.isfinite(history[-1]).all():
            raise FloatingPointError("nonfinite residual")
        if max(history[-1]) < tol:
            energy = -np.log(Q) + np.mean(chi_n*a*b-wa*a-wb*b)
            return Solution(x, a, b, p, u, energy, np.array(history),
                            np.max(abs(cuts/Q-1)))

        # Positive pressure increment reduces overpacking. Scale the two
        # residuals to comparable field units only for the update.
        r = np.r_[max(chi_n/2, 1.)*inc, exchange]
        fields.append(y)
        residuals.append(r)
        if len(fields) > depth+1:
            fields.pop(0)
            residuals.pop(0)
        trial = y + mix*r
        if depth and it >= 50:
            dy = np.diff(fields, axis=0).T
            dr = np.diff(residuals, axis=0).T
            coeff = np.linalg.lstsq(dr, r, rcond=1e-10)[0]
            trial -= np.einsum("ij,j->i", dy + mix*dr, coeff)
        trial[:nx] -= trial[:nx].mean()  # pressure gauge
        y = trial
    raise RuntimeError(f"no convergence after {max_iter} evaluations: {history[-1]}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for name, value in dict(chi_n=15., length=3.6, nx=64, ns=100, f=0.5,
                            seed=4., tol=1e-8, max_iter=1500, depth=8, mix=0.12).items():
        parser.add_argument("--"+name.replace("_", "-"), type=type(value), default=value,
                            help=f"default {value}")
    parser.add_argument("--out", type=Path, help="optional output directory")
    params = vars(parser.parse_args())
    out = params.pop("out")
    sol = solve(**params)
    dis = params["chi_n"]*params["f"]*(1-params["f"])
    print(f"evaluations={len(sol.history)}  F={sol.energy:.10f}  dF={sol.energy-dis:+.10f}")
    print(f"mean_A={sol.a.mean():.8f}  range_A={np.ptp(sol.a):.8f}  cut_error={sol.cut_error:.2e}")
    print("incompressibility=%.3e  exchange=%.3e" % tuple(sol.history[-1]))
    if out:
        out.mkdir(parents=True, exist_ok=True)
        np.savetxt(out/"profile.csv", np.c_[sol.x, sol.a, sol.b, sol.p, sol.u],
                   delimiter=",", header="x,phiA,phiB,p,u", comments="")
        np.savetxt(out/"residuals.csv", sol.history, delimiter=",",
                   header="incompressibility,exchange", comments="")
