"""Search cell sizes, compare ordered solutions with DIS and log every trial."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

if __package__:
    from .scft_nd import solve, CASES
else:
    from scft_nd import solve, CASES


def optimize(phase, f, X, n=24, ns=100):
    """Local bracket + quadratic interpolation; never use predicted F as data."""
    center = {"LAM": 3.9, "HEX": 4.2, "BCC": 4.65, "G": 9.25}[phase]
    center *= (X/20)**.17
    step = .09*center
    trials, valid = [], []

    def evaluate(edge, warm=False):
        nearest = min(valid, key=lambda s: abs(s.edge-edge)) if valid and warm else None
        for initial in ([nearest, None] if nearest else [None]):
            row = dict(X=X, f=f, phase=phase, n=n, ns=ns, edge=edge,
                       init="continued" if initial else "seed",
                       status="failed", delta="", amplitude="", overlap="",
                       residual="", cut="", iterations="")
            trials.append(row)
            try:
                with np.errstate(over="raise", invalid="raise", divide="raise"):
                    s = solve(phase, X, f, edge, n, ns, start=initial, max_iter=140)
            except (FloatingPointError, RuntimeError, np.linalg.LinAlgError):
                continue
            row.update(status=s.status, delta=s.delta, amplitude=np.ptp(s.a),
                       overlap=s.overlap, residual=s.history[-1].max(),
                       cut=s.cut_error, iterations=len(s.history))
            if s.status == "ordered":
                valid.append(s)
                return s
        return None

    for offset in [0, -1, 1]:
        evaluate(center+offset*step, warm=True)
    if not valid:
        return None, trials, "failed" if any(t["status"] == "failed" for t in trials) else "absent"

    # Expand or bisect the side that lacks a higher-energy ordered solution.
    for _ in range(4):
        valid.sort(key=lambda s: s.edge)
        j = int(np.argmin([s.energy for s in valid]))
        if 0 < j < len(valid)-1:
            break
        sign = -1 if j == 0 else 1
        end = valid[j].edge
        gaps = [abs(t["edge"]-end) for t in trials if (t["edge"]-end)*sign > 1e-8]
        distance = min(gaps)/2 if gaps else step
        if evaluate(end+sign*distance, warm=True) is None and distance < step/3:
            break

    for _ in range(2):
        valid.sort(key=lambda s: s.edge)
        j = int(np.argmin([s.energy for s in valid]))
        if j == 0 or j == len(valid)-1:
            return valid[j], trials, "edge"
        triplet = valid[j-1:j+2]
        a, b, _ = np.polyfit([s.edge for s in triplet], [s.delta for s in triplet], 2)
        if a <= 0:
            break
        edge = -b/(2*a)
        if not triplet[0].edge < edge < triplet[2].edge or abs(edge-valid[j].edge) < 1e-5:
            break
        if evaluate(edge, warm=True) is None:
            break
    return min(valid, key=lambda s: s.energy), trials, "bracketed"


def point(job):
    X, f, n, ng, ns = job
    row = dict(X=X, f=f, DIS=0.)
    logs = []
    energies = [(0., "DIS")]
    flags = []
    for phase in CASES:
        s, trials, status = optimize(phase, f, X, ng if phase == "G" else n, ns)
        logs.extend(trials)
        row[phase] = s.delta if s else ""
        row[phase+"_edge"] = s.edge if s else ""
        row[phase+"_status"] = status
        if s:
            energies.append((s.delta, phase))
        if status in ("failed", "edge"):
            flags.append(phase)
    energies.sort()
    row.update(best=energies[0][1], delta=energies[0][0],
               gap=energies[1][0]-energies[0][0] if len(energies)>1 else "",
               incomplete=" ".join(flags))
    return row, logs


def scan(jobs, out, workers=1):
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with (out/"phases.csv").open("w", newline="") as f1, (out/"trials.csv").open("w", newline="") as f2:
        with ProcessPoolExecutor(workers) as pool:
            for i, (row, logs) in enumerate(pool.map(point, jobs)):
                if i == 0:
                    summary = csv.DictWriter(f1, fieldnames=row.keys(), lineterminator="\n")
                    details = csv.DictWriter(f2, fieldnames=logs[0].keys(), lineterminator="\n")
                    summary.writeheader()
                    details.writeheader()
                summary.writerow(row)
                details.writerows(logs)
                f1.flush()
                f2.flush()
                print(row["X"], row["f"], row["best"], "%.7f" % row["delta"],
                      row["incomplete"], flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--x", type=float, nargs="+", default=[12, 16, 20, 24])
    ap.add_argument("--f", type=float, nargs="+",
                    default=[i/100 for i in sorted([*range(18, 51, 2), 35, 37])])
    ap.add_argument("--n", type=int, default=24)
    ap.add_argument("--ng", type=int, default=32)
    ap.add_argument("--ns", type=int, default=100)
    ap.add_argument("--workers", type=int, default=1)
    ap.add_argument("--out", type=Path, default=Path("output/scan"))
    args = ap.parse_args()
    jobs = [(X, f, args.n, args.ng, args.ns) for X in args.x for f in args.f]
    if any(X <= 0 or not 0 < f <= .5 or abs(round(f*ns)-f*ns) > 1e-9
           for X, f, _, _, ns in jobs):
        ap.error("use X > 0, 0 < f <= 0.5, integer f*ns")
    scan(jobs, args.out, args.workers)
