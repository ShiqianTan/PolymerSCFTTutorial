"""Run the upstream Fortran examples in isolated output directories."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import shutil
import subprocess


def run(binary, cases, out, workers=2, select="*"):
    tasks = sorted(cases.glob(select + "/param") if select != "*" else cases.rglob("param"))
    if not tasks:
        raise ValueError("no param files found")
    binary = binary.resolve(strict=True)

    def launch(param):
        label = param.parent.relative_to(cases)
        dest = out/label
        # Never mix new results with a previous run.
        (dest/"out").mkdir(parents=True, exist_ok=False)
        for name in ("param", "in.omega"):
            shutil.copyfile(param.parent/name, dest/name)
        print("start", label, flush=True)
        with (dest/"param").open("rb") as inp, (dest/"log").open("wb") as log:
            result = subprocess.run([str(binary)], cwd=dest, stdin=inp, stdout=log,
                                    stderr=subprocess.STDOUT, check=False)
        (dest/"exitcode").write_text(str(result.returncode)+"\n")
        print("exit", result.returncode, label, flush=True)
        return result.returncode

    with ThreadPoolExecutor(max_workers=workers) as pool:
        codes = list(pool.map(launch, tasks))
    if any(codes):
        raise SystemExit("one or more nonzero exit codes; inspect logs")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("cases", type=Path)
    ap.add_argument("--out", type=Path, default=Path("output/pscf"))
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--select", default="*", help="case path, e.g. diblock/lam/iterate")
    run(**vars(ap.parse_args()))
