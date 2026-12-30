"""Locate a pairwise free-energy crossing at fixed f, varying chi*N."""
import argparse
import csv
from pathlib import Path

if __package__:
    from .phase_scan import optimize, CASES
else:
    from phase_scan import optimize, CASES


def crossing(left="BCC", right="DIS", f=.22, lo=19., hi=19.25,
             n=24, ng=32, ns=200, xtol=.001):
    """Return bracket and evaluations. Check other phases separately."""
    if left == right or not (0 < lo < hi and xtol > 0):
        raise ValueError("use distinct phases and positive, ordered bounds")
    records = []

    def evaluate(X):
        record = dict(X=X, f=f)
        for phase in (left, right):
            if phase == "DIS":
                record[phase] = 0.
                continue
            state, _, status = optimize(phase, f, X, ng if phase == "G" else n, ns)
            if status != "bracketed":
                raise RuntimeError(f"lost {phase} at X={X:g} ({status}); check initial fields and cell sizes")
            record[phase] = state.delta
            record[phase+"_edge"] = state.edge
            record[phase+"_amplitude"] = state.a.max()-state.a.min()
        record["difference"] = record[left]-record[right]
        records.append(record)
        return record["difference"]

    a, b = evaluate(lo), evaluate(hi)
    if a*b > 0:
        raise ValueError("no sign change between endpoints")
    while hi-lo > xtol:
        mid = (lo+hi)/2
        if mid in (lo, hi):
            raise ValueError("xtol below floating-point resolution")
        m = evaluate(mid)
        if a*m <= 0:
            hi = mid
        else:
            lo, a = mid, m
    return lo, hi, records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key, val in dict(f=.22, lo=19., hi=19.25, n=24, ng=32, ns=200, xtol=.001).items():
        parser.add_argument("--"+key, type=type(val), default=val)
    parser.add_argument("--left", choices=[*CASES, "DIS"], default="BCC")
    parser.add_argument("--right", choices=[*CASES, "DIS"], default="DIS")
    parser.add_argument("--out", type=Path, default=Path("output/boundary.csv"))
    args = vars(parser.parse_args())
    out = args.pop("out")
    lo, hi, rows = crossing(**args)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Pairwise crossing {args['left']}/{args['right']}: {lo:.8f} <= chi*N <= {hi:.8f}")
