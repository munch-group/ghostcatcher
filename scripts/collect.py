"""
Gather GhostCatcher runs under names that do not depend on their samples.

    python collect.py run PREFIX TARGETS OUT_DIR --chromosomes NAME=NUMBER [...]
        --log LOG --maps MAPS [--no-hmm] [--haploid] [--sources S [S ...]]

PREFIX is the --output of ghost_catcher.py; its other files are named after
the target haplotypes. LOG is what it printed, and MAPS<NUMBER>.txt are the
genetic maps. Writes to OUT_DIR:

- local_ancestry.tsv.gz: haplotype, sample, population, chrom, pos, cM and
  the posterior probability of each component (prob_0, ...);
- summary.tsv: per component its proportion (HMM and no-HMM) and expected R2,
  and the expected R2, admixture time (generations) and final log-likelihood
  of the run. Without the HMM there is no admixture time, and for haploid
  samples no expected R2, which compares an individual's two haplotypes;
- coal.txt, coal_nohmm.txt: coalescence rates per component and population
  (Relate's .coal format, epochs in generations);
- gamma.npy, props.npy, tadmix.npy, loglikelihood.txt, tau.txt.

    python collect.py coal PREFIX TARGETS OUT

copies the run's coalescence rates.

    python collect.py parameters PREFIX TARGETS OUT_DIR
    python collect.py score PREFIX TARGETS COMPONENTS CHROM
    python collect.py compare SCORES [SCORES ...]

serve the cross-validation: the fitted rates and proportions (gamma.npy,
props.npy), a line with the log-likelihood of a test chromosome, and the
table of all such lines with the sum for each number of components.
"""

import argparse
import glob
import re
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


def read_targets(path):
    """(table of target haplotypes, the label ghost_catcher.py gives them)."""
    targets = pd.read_csv(path, sep="\t", dtype={"sample": str, "population": str})
    return targets, "_".join(map(str, targets.haplotype))[:100]


def coal_file(path):
    # with more than 10 populations .coal holds a selection, .coal.all all
    return path + ".all" if Path(path + ".all").exists() else path


def map_position(path, positions):
    """cM at `positions`, from the rates of a HapMap map as in ghost_catcher.py."""
    table = pd.read_csv(path, sep="\t", header=0, names=["chrom", "pos", "rate", "cM"])
    steps = table.rate.to_numpy()[:-1] * np.diff(table.pos) / 1e6
    return np.interp(positions, table.pos, np.concatenate([[0], np.cumsum(steps)]))


def expected_r2(log, components):
    """(overall, per component) expected R2 of the run, printed after its EM."""
    total = re.search(r"^Final expected R2 = (\S+)", log, re.MULTILINE)
    each = re.search(r"^Per ancestry expected R2 = \[([^\]]*)\]", log, re.MULTILINE)
    if not total or not each or len(each[1].split()) != components:
        sys.exit("no expected R2 in the output of ghost_catcher.py")
    return float(total[1]), [float(v) for v in each[1].split()]


def run(args):
    out = Path(args.out)
    names = {int(c.rsplit("=", 1)[1]): c.rsplit("=", 1)[0] for c in args.chromosomes}
    targets, label = read_targets(args.targets)
    prefix = args.prefix

    tables = []
    for row in targets.itertuples():
        df = pd.read_csv(f"{prefix}_overall_membership_{row.sample}_sample_id_"
                         f"{row.haplotype}.csv", sep="\t")
        probs = [c for c in df.columns if c.startswith("prob_")]
        if args.no_hmm:  # genpos is then a count of windows
            cm = pd.Series(0.0, index=df.index)
            for number, chrom in df.groupby("chr"):
                cm[chrom.index] = map_position(f"{args.maps}{int(number)}.txt", chrom.pos)
        else:
            cm = 100 * df.genpos
        table = pd.DataFrame({
            "haplotype": row.haplotype, "sample": row.sample, "population": row.population,
            "chrom": df.chr.astype(int).map(names), "pos": df.pos.astype(int),
            "cM": cm.round(8)})
        tables.append(pd.concat([table, df[probs].round(6)], axis=1))
    pd.concat(tables).to_csv(out / "local_ancestry.tsv.gz", sep="\t", index=False,
                             compression={"method": "gzip", "mtime": 0})

    files = {
        "coal.txt": coal_file(f"{prefix}_{label}.coal"),
        "coal_nohmm.txt": coal_file(f"{prefix}_nohmm_{label}.coal"),
        "gamma.npy": f"{prefix}_gamma_{label}.npy",
        "props.npy": f"{prefix}_props_{label}.npy",
        "tadmix.npy": f"{prefix}_tadmix_{label}.npy",
        "loglikelihood.txt": f"{prefix}_{label}.logl",
        "tau.txt": f"{prefix}_{label}.tau",
    }
    for name, source in files.items():
        shutil.copyfile(one(glob.escape(source)), out / name)

    props = np.load(files["props.npy"])
    if args.haploid:
        r2, component_r2 = np.nan, np.nan
    else:
        r2, component_r2 = expected_r2(Path(args.log).read_text(), len(props))
    summary = pd.DataFrame({
        "component": range(len(props)),
        "proportion": props,
        "proportion_nohmm": np.load(f"{prefix}_props_nohmm_{label}.npy"),
        "component_expected_r2": component_r2,
        "expected_r2": r2,
        "admixture_time": np.nan if args.no_hmm else float(np.load(files["tadmix.npy"])),
        "log_likelihood": float(Path(files["loglikelihood.txt"]).read_text().split()[-1]),
    })
    if args.sources:
        summary.insert(1, "source", args.sources)
    summary.to_csv(out / "summary.tsv", sep="\t", index=False, na_rep="NA")


def coal(args):
    _, label = read_targets(args.targets)
    shutil.copyfile(coal_file(f"{args.prefix}_{label}.coal"), args.out)


def parameters(args):
    _, label = read_targets(args.targets)
    for name in ("gamma", "props"):
        shutil.copyfile(f"{args.prefix}_{name}_{label}.npy", Path(args.out) / f"{name}.npy")


def score(args):
    _, label = read_targets(args.targets)
    value = Path(f"{args.prefix}_{label}.logl").read_text().split()[-1]
    print(args.components, args.chrom, value, sep="\t")


def compare(args):
    table = pd.concat([pd.read_csv(f, sep="\t", names=["num_clusters", "chrom", "value"],
                                   dtype={"chrom": str}) for f in args.scores])
    chroms = list(dict.fromkeys(table.chrom))
    wide = table.pivot(index="num_clusters", columns="chrom", values="value")[chroms]
    wide.columns = [f"log_likelihood_{c}" for c in chroms]
    total = wide.sum(axis=1)
    wide.insert(0, "log_likelihood", total)
    wide.insert(1, "difference_from_best", total - total.max())
    wide.sort_index().to_csv(sys.stdout, sep="\t")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)

    def command(function, *names):
        p = sub.add_parser(function.__name__)
        for name in names:
            p.add_argument(name)
        p.set_defaults(func=function)
        return p

    p = command(run, "prefix", "targets", "out")
    p.add_argument("--chromosomes", nargs="+", required=True)
    p.add_argument("--log", required=True)
    p.add_argument("--maps", required=True)
    p.add_argument("--no-hmm", action="store_true")
    p.add_argument("--haploid", action="store_true")
    p.add_argument("--sources", nargs="+")
    command(coal, "prefix", "targets", "out")
    command(parameters, "prefix", "targets", "out")
    command(score, "prefix", "targets", "components", "chrom")
    command(compare).add_argument("scores", nargs="+")
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
