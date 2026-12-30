"""Incompressible Gaussian AB diblock. Wave number k is measured in 1/Rg."""
import numpy as np


def threshold(k, f=0.5):
    """chi*N at which ONE Fourier mode becomes unstable (k > 0)."""
    if not 0 < f < 1:
        raise ValueError("0 < f < 1 required")
    k = np.asarray(k, dtype=float)
    if np.any(k <= 0) or not np.all(np.isfinite(k)):
        raise ValueError("k must be finite and positive")
    x = k**2

    def diagonal(a):
        z = a*x
        # expm1 avoids cancellation of exp(-z) with 1.
        return 2*(z + np.expm1(-z))/x**2

    aa, bb = diagonal(f), diagonal(1-f)
    ab = np.expm1(-f*x)*np.expm1(-(1-f)*x)/x**2
    return (aa+bb+2*ab)/(2*(aa*bb-ab**2))


def spinodal(f=0.5):
    """Refine a bracketed minimum. Intended for 0.05 <= f <= 0.95."""
    k = np.linspace(0.1, 12, 1200)
    j = np.argmin(threshold(k, f))
    if j in (0, len(k)-1):
        raise ValueError("enlarge the search interval")
    lo, hi = k[j-1], k[j+1]
    for _ in range(40):
        a, b = (2*lo+hi)/3, (lo+2*hi)/3
        if threshold(a, f) < threshold(b, f):
            hi = b
        else:
            lo = a
    k = (lo+hi)/2
    return k, threshold(k, f)


if __name__ == "__main__":
    print(" f       k*      (chi N)s     D*/Rg")
    for fraction in [0.2, 0.3, 0.4, 0.5]:
        mode, value = spinodal(fraction)
        print(f"{fraction:.2f}   {mode:8.5f}   {value:9.5f}   {2*np.pi/mode:8.5f}")
