"""
Gather one GhostCatcher run under names that do not depend on its samples.

    python collect.py PREFIX TARGETS OUT_DIR NAME=NUMBER [NAME=NUMBER ...]

PREFIX is the --output of ghost_catcher.py; its other files are named after
the target haplotypes. Writes to OUT_DIR:

- local_ancestry.tsv.gz: haplotype, sample, population, chrom, pos, cM and
  the posterior probability of each component (prob_0, ...);
- summary.tsv: per component its proportion (HMM and no-HMM), and the
  admixture time (generations) and final log-likelihood of the run;
- coal.txt, coal_nohmm.txt: coalescence rates per component and population
  (Relate's .coal format, epochs in generations);
- gamma.npy, props.npy, tadmix.npy, loglikelihood.txt, tau.txt.
"""

import glob
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def one(pattern):
    found = glob.glob(pattern)
    if len(found) != 1:
        sys.exit(f"expected one file {pattern}, found {len(found)}")
    return found[0]


def main():
    prefix, targets, out, *chromosomes = sys.argv[1:]
    out = Path(out)
    names = {int(c.rsplit("=", 1)[1]): c.rsplit("=", 1)[0] for c in chromosomes}
    targets = pd.read_csv(targets, sep="\t", dtype={"sample": str, "population": str})
    label = "_".join(map(str, targets.haplotype))[:100]  # as ghost_catcher.py

    tables = []
    for row in targets.itertuples():
        df = pd.read_csv(f"{prefix}_overall_membership_{row.sample}_sample_id_"
                         f"{row.haplotype}.csv", sep="\t")
        probs = [c for c in df.columns if c.startswith("prob_")]
        table = pd.DataFrame({
            "haplotype": row.haplotype, "sample": row.sample, "population": row.population,
            "chrom": df.chr.astype(int).map(names), "pos": df.pos.astype(int),
            "cM": (100 * df.genpos).round(8)})
        tables.append(pd.concat([table, df[probs].round(6)], axis=1))
    pd.concat(tables).to_csv(out / "local_ancestry.tsv.gz", sep="\t", index=False,
                             compression={"method": "gzip", "mtime": 0})

    files = {
        "coal.txt": f"{prefix}_{label}.coal",
        "coal_nohmm.txt": f"{prefix}_nohmm_{label}.coal",
        "gamma.npy": f"{prefix}_gamma_{label}.npy",
        "props.npy": f"{prefix}_props_{label}.npy",
        "tadmix.npy": f"{prefix}_tadmix_{label}.npy",
        "loglikelihood.txt": f"{prefix}_{label}.logl",
        "tau.txt": f"{prefix}_{label}.tau",
    }
    for name, source in files.items():
        # with more than 10 populations .coal holds a selection, .coal.all all
        if Path(source + ".all").exists():
            source += ".all"
        shutil.copyfile(one(glob.escape(source)), out / name)

    props = np.load(files["props.npy"])
    summary = pd.DataFrame({
        "component": range(len(props)),
        "proportion": props,
        "proportion_nohmm": np.load(f"{prefix}_props_nohmm_{label}.npy"),
        "admixture_time": float(np.load(files["tadmix.npy"])),
        "log_likelihood": float(Path(files["loglikelihood.txt"]).read_text().split()[-1]),
    })
    summary.to_csv(out / "summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    main()
