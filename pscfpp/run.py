"""Run a pinned subset of dmorse/pscfpp, always in fresh case directories."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess

import numpy as np

REV = "4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3"
# path, param, command. Source examples are never modified.
RADIAL = {
    "sphere": ("spherical", "param.c1_am", "command.1"),
    "sphere_nr": ("spherical", "param.c1_nr", "command.1"),
    "sphere_mu": ("spherical", "param.g1", "command.1"),
    "cylinder": ("cylindrical", "param_am", "command"),
    "cylinder_nr": ("cylindrical", "param_nr", "command"),
    "sweep_phi": ("spherical", "param.cs1_am", "command.s1"),
    "sweep_mu": ("spherical", "param.gs", "command.s2"),
}
PHASES = {"lam": (1, 32), "hex": (2, 24), "bcc": (3, 20), "gyr": (3, 24)}


def prepare(src, case, param, command):
    case.mkdir(parents=True)
    (case/"out").mkdir()
    shutil.copytree(src/"in", case/"in")
    for origin, target in [(param, "param"), (command, "command")]:
        shutil.copyfile(src/origin, case/target)


def extra_output(case, refine):
    """Ask for per-block densities, optionally halve dr using interpolated seeds."""
    cmd = case/"command"
    s = cmd.read_text()
    if "WRITE_BLOCK_C" not in s:
        s = s.replace("FINISH", "WRITE_BLOCK_C out/b\nWRITE_Q_VERTEX 0 1 out/q\nFINISH")
        cmd.write_text(s)
    if refine:
        p = case/"param"
        p.write_text(re.sub(r"nx\s+401", "nx 801", p.read_text()))
        w = case/s.split()[1]
        old = np.loadtxt(w, skiprows=2)
        fine = np.arange(801)
        cols = [np.interp(fine/2, old[:, 0], y) for y in old[:, 1:].T]
        np.savetxt(w, np.column_stack([fine, *cols]), fmt="%5d %20.12e %20.12e",
                   header="nx 801\nnm 2", comments="")


def matched(case, dim, n):
    """Match the meshes in chapter 9, starting exclusively from C++ seeds."""
    p = case/"param"
    s = p.read_text()
    for pattern, replacement in [
            (r"blocks\[\s*0\s+[\d.]+\s+1\s+[\d.]+", "blocks[\n        0 0.36\n        1 0.64"),
            (r"chi\(\s*1\s+0\s+[\d.]+", "chi(\n       1 0 20.0"),
            (r"mesh[^\n]+", "mesh " + " ".join([str(n)]*dim)),
            (r"epsilon\s+\S+", "epsilon 1.0e-9"),
            (r"maxItr\s+\d+", "maxItr 500"),
            (r"maxHist\s+\d+", "maxHist 40")]:
        s, count = re.subn(pattern, replacement, s)
        if count != 1:
            raise ValueError((p, pattern))
    p.write_text(s)
    (case/"command").write_text("READ_W_BASIS in/w.bf\nITERATE\nWRITE_W_BASIS out/w.bf\n"
                                "WRITE_C_BASIS out/c.bf\nWRITE_C_RGRID out/c.rf\nFINISH\n")
    w = case/"in/w.bf"
    lines = w.read_text().splitlines()
    # Keep only the constant and first five low-frequency stars.
    assert lines[13].strip() == "N_basis"
    lines[14] = "6"
    w.write_text("\n".join(lines[:21])+"\n")


def execute(root, case, dim=0):
    args = ["pscf_rpc", "-d", str(dim)] if dim else ["pscf_1d"]
    args.extend(["-e", "-p", "param", "-c", "command"])
    print(case.name, *args, flush=True)
    with (case/"log").open("w") as log:
        status = subprocess.run([root/"bin"/args[0], *args[1:]], cwd=case,
                                stdout=log, stderr=subprocess.STDOUT)
    text = (case/"log").read_text()
    if status.returncode or not text.strip().endswith("FINISH") or "Converged" not in text:
        raise RuntimeError(f"Check {case}/log\n{text[-700:]}")


def run(root, dest, names):
    rev = subprocess.check_output(["git", "-C", root, "rev-parse", "HEAD"], text=True).strip()
    if rev != REV:
        raise ValueError(f"Expected {REV}, got {rev}")
    for name in names:
        case = dest/name
        if name in RADIAL or name in ("sphere_fine", "cylinder_fine", "cylinder_blocks"):
            source, param, command = RADIAL[name if name in RADIAL else name.split("_")[0]]
            prepare(root/"examples/1d"/source/"1", case, param, command)
            if name.startswith("sweep"):
                (case/("csl" if name == "sweep_phi" else "gs")).mkdir()
            if name not in RADIAL:
                extra_output(case, name.endswith("_fine"))
            execute(root, case)
        else:
            phase = name.split("_")[-1]
            dim, n = PHASES[phase]
            prepare(root/"examples/rpc/scf/diblock"/phase, case, "param", "command")
            if name.startswith("match_"):
                matched(case, dim, n)
            execute(root, case, dim)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path("output/pscfpp"))
    parser.add_argument("--out", type=Path, default=Path("output/pp"))
    all_cases = [*RADIAL, "cylinder_blocks", "sphere_fine", "cylinder_fine",
                 *PHASES, *["match_"+p for p in PHASES]]
    parser.add_argument("--cases", nargs="+", choices=all_cases, default=all_cases)
    args = parser.parse_args()
    run(args.root.resolve(), args.out, args.cases)
