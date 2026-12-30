"""Additional controlled comparison; original upstream files stay unchanged."""
import argparse
from pathlib import Path
import shutil
from run import run


def prepare(raw, dest):
    # Upstream sweep indices whose first block fraction is 0.36.
    for phase, i in dict(lam=7, hex=2, bcc=3, gyr=9).items():
        original = raw/"diblock"/phase/"sweep"/"out"
        source = original/f"{i}.out"
        lines = [line.strip() for line in source.read_text().splitlines()]
        lines = lines[:lines.index("FINISH")]
        if abs(float(lines[lines.index("block_length")+1].split()[0])-.36) > 1e-6:
            raise ValueError(f"unexpected composition in {source}")
        X = 20 if phase == "hex" else 15
        if abs(float(lines[lines.index("chi")+1])-X) > 1e-6:
            raise ValueError(f"unexpected interaction in {source}")
        for name, value in dict(chi=str(X), block_length="0.36 0.64", max_itr="80",
                                input_filename="'in.omega'", output_prefix="'out/'").items():
            lines[lines.index(name)+1] = value
        lines += ["SWEEP", "s_max", "5.0", "d_chi", "-1.0" if X==20 else "1.0",
                  "end_increments", "", "FINISH", ""]
        case = dest/phase
        case.mkdir(parents=True, exist_ok=False)
        (case/"param").write_text("\n".join(lines)+"\n")
        shutil.copyfile(original/f"{i}.omega", case/"in.omega")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("--raw", type=Path, default=Path("output/pscf"))
    ap.add_argument("--out", type=Path, default=Path("output/matched"))
    args = ap.parse_args()
    prepare(args.raw, args.out/"inputs")
    run(args.binary, args.out/"inputs", args.out/"results", workers=4)
