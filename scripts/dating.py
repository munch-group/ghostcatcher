"""
Date the admixture with GhostCatcher's ld_curve_dating.py.

    python dating.py PROGRAM ANCESTRY WORK OUT_TABLE OUT_FIGURE
        --chromosomes NAME=NUMBER [...] --mode MODE [--genome-build B]
        [--haploid] [further options]

ANCESTRY is local_ancestry.tsv.gz (see collect.py). It is split in the folder
WORK into the per-haplotype files the program reads, under haplotype numbers
of equal length: the program looks for a haplotype's file with
'*<number>.csv', so that 2 would also match 12.
The program runs with pandas' copy-on-write: it averages an individual's two
haplotypes in a slice of its table each time it compares two individuals, and
without copy-on-write that changes the table, so that the first haplotype
approaches the second the more individuals there are.
Writes the estimates as a table (block: the jackknife block left out, or
'all'; t_admix1 and, by mode, t_admix2 and weight or mu; negloglike) and the
figure of coancestry curves.
"""

import argparse
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

NUMBER = r"([-+]?[0-9.]+(?:[eE][-+]?[0-9]+)?|nan|inf)"
FIELDS = ("t_admix1", "t_admix2", "weight", "mu", "negloglike")


def parse(text):
    """The program's 'Block: ...' and 'Overall, ...' lines as dicts."""
    rows = []
    for line in text.splitlines():
        m = re.match(r"(?:Block: (\d+)|(Overall)), ", line)
        if not m:
            continue
        row = {"block": m[1] if m[1] is not None else "all"}
        for field in FIELDS:
            v = re.search(rf"\b{field}: \[?\s*{NUMBER}", line)
            if v:
                row[field] = v[1]
        rows.append(row)
    return rows


def main():
    import pandas as pd

    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    for name in ("program", "ancestry", "work", "out_table", "out_figure"):
        parser.add_argument(name)
    parser.add_argument("--chromosomes", nargs="+", required=True)
    parser.add_argument("--mode", required=True)
    parser.add_argument("--genome-build")
    parser.add_argument("--haploid", action="store_true")
    args, further = parser.parse_known_args()

    work = Path(args.work)
    numbers = {name: int(n) for name, n in
               (c.rsplit("=", 1) for c in args.chromosomes)}
    df = pd.read_csv(args.ancestry, sep="\t", dtype={"chrom": str})
    probs = [c for c in df.columns if c.startswith("prob_")]
    df["chr"] = df.chrom.map(numbers)
    df["genpos"] = df.cM / 100
    for i, (_, table) in enumerate(df.groupby("haplotype", sort=True)):
        table[["chr", "pos", *probs, "genpos"]].to_csv(
            work / f"run_overall_membership_x_sample_id_{100000 + i}.csv",
            sep="\t", index=False)

    command = [sys.executable, args.program, "--output", str(work / "run"),
               "--mode", args.mode, "--haploid", str(args.haploid), *further]
    if args.genome_build:
        command += ["--genome_build", args.genome_build]
    done = subprocess.run(command, stdout=subprocess.PIPE, text=True,
                          stdin=subprocess.DEVNULL,
                          env={**os.environ, "PANDAS_COPY_ON_WRITE": "1"})
    print(done.stdout)
    if done.returncode:
        sys.exit(done.returncode)

    results = parse(done.stdout)
    if not results or results[-1]["block"] != "all" or "t_admix1" not in results[-1]:
        sys.exit("no overall estimate in the output of ld_curve_dating.py")
    columns = [c for c in FIELDS if c in results[-1]]
    with open(args.out_table, "w") as f:
        print("block", *columns, sep="\t", file=f)
        for row in results:
            print(row["block"], *(row.get(c, "NA") for c in columns), sep="\t", file=f)
    shutil.copyfile(work / f"run_{args.mode}ld_curve.pdf", args.out_figure)


if __name__ == "__main__":
    main()
