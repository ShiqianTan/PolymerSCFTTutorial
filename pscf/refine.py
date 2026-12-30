"""Independent PSCF refinements for the largest Python/PSCF difference."""
import argparse
from pathlib import Path
import shutil
from run import run

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("--matched", type=Path, default=Path("output/matched/results"))
    ap.add_argument("--out", type=Path, default=Path("output/check-g"))
    args = ap.parse_args()
    src = args.matched/"gyr/out"
    lines = [s.strip() for s in (src/"5.out").read_text().splitlines()]
    if abs(float(lines[lines.index("chi")+1])-20) > 1e-6:
        raise ValueError("expected chi N = 20")
    lines = lines[:lines.index("FINISH")+1]
    for n, ds in [(24, .005), (32, .005)]:
        dest = args.out/"inputs"/f"gyr{n}"
        dest.mkdir(parents=True, exist_ok=False)
        for name, value in {"ngrid":f"{n} {n} {n}", "chain_step":str(ds),
                            "chi":"20.0", "input_filename":"'in.omega'"}.items():
            lines[lines.index(name)+1] = value
        (dest/"param").write_text("\n".join(lines)+"\n")
        shutil.copyfile(src/"5.omega", dest/"in.omega")
    run(args.binary, args.out/"inputs", args.out/"results")
