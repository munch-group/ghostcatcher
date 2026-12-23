"""
Input files for GhostCatcher, from Relate's and other common formats.

    python prepare.py labels TREES POPLABELS OUT_LABELS OUT_TARGETS
        --targets T [T ...] [--references R [R ...]] [--without W [W ...]]
        [--limit N] [--haploid]

writes GhostCatcher's population labels (ID GROUP SAMPLING_TIME INCLUDE) and
the table of target haplotypes (haplotype, sample, population). POPLABELS is
Relate's file (header 'sample population group sex') or GhostCatcher's own
(header 'ID GROUP SAMPLING_TIME INCLUDE'), with the samples in the order of
the trees: one line per diploid individual, or, with --haploid, one per
haplotype. Targets are populations or sample names. INCLUDE is 1 for the
references (default: all populations) and for the targets. --without leaves
out populations or samples, and --limit keeps the first N targets.

    python prepare.py rates LABELS TARGETS OUT.coal --sources S [S ...]
        (--file COAL | --estimated S=COAL [S=COAL ...])
        --years-per-generation Y --start-time A --end-time B --num-epochs N

writes the coalescence rates of the sources with every reference population,
in the epochs of the analysis, for ghost_catcher.py --load_gamma. COAL is a
.coal file of Relate (rates between named populations) or of GhostCatcher
(rates of components: one per source, in the same order).

    python prepare.py map TREES LABELS MAP NUMBER OUT_MAP [--haploid]

checks that the trees have Relate's edge metadata and as many samples as the
labels, and writes the genetic map in the HapMap format GhostCatcher reads.
MAP is in Relate's format (position, cM/Mb, cM) or HapMap's (chromosome,
position, cM/Mb, cM), with a header line, gzipped or not.

    python prepare.py mask REGIONS OUT_DIR NAME=NUMBER [NAME=NUMBER ...]

writes the regions to leave out (chromosome, start, end[, description]; no
header) under the two names GhostCatcher's programs look for.
"""

import argparse
import gzip
import sys
from pathlib import Path


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_poplabels(path):
    """[(sample, population, sampling time, include)] in file order."""
    rows = []
    with open(path) as f:
        header = f.readline().split()
        native = header == ["ID", "GROUP", "SAMPLING_TIME", "INCLUDE"]
        if not native and header[:2] != ["sample", "population"]:
            sys.exit(f"{path}: the first line must be 'sample population group sex' "
                     f"(Relate) or 'ID GROUP SAMPLING_TIME INCLUDE' (GhostCatcher)")
        for n, line in enumerate(f, 2):
            fields = line.split()
            if not fields:
                continue
            if len(fields) < (4 if native else 2):
                sys.exit(f"{path}:{n}: too few columns")
            time, include = (fields[2], fields[3] == "1") if native else ("0", True)
            rows.append((fields[0], fields[1], time, include))
    return rows


def select(rows, targets, references, without=(), limit=None):
    """(rows with INCLUDE set, indices of the target rows)."""
    populations = {r[1] for r in rows}
    unknown = [t for t in targets if t not in populations | {r[0] for r in rows}]
    unknown += [r for r in references or [] if r not in populations]
    unknown += [w for w in without if w not in populations | {r[0] for r in rows}]
    if unknown:
        sys.exit(f"not in the population labels: {', '.join(unknown)}")
    # (a name that is given as a target too stays one)
    left_out = {i for i, r in enumerate(rows) if (r[0] in without or r[1] in without)
                and not (set(without) & set(targets) & {r[0], r[1]})}
    chosen = [i for i, r in enumerate(rows)
              if (r[0] in targets or r[1] in targets) and i not in left_out][:limit]
    if not chosen:
        sys.exit(f"no samples of {', '.join(targets)} besides the analysis' targets")
    out = []
    for i, (sample, population, time, include) in enumerate(rows):
        if references is not None:
            include = population in references
        include = include and i not in left_out
        out.append((sample, population, time, int(include or i in chosen)))
    if not any(r[3] for i, r in enumerate(out) if i not in chosen):
        sys.exit("no reference samples besides the targets")
    return out, chosen


def check_counts(ts, n_rows, haploid, what):
    expected = n_rows if haploid else 2 * n_rows
    if ts.num_samples != expected:
        kind = "haploid samples" if haploid else "diploid individuals"
        sys.exit(f"{what}: {ts.num_samples} haplotypes in the trees, but the population "
                 f"labels list {n_rows} {kind}. They must be the samples of the trees, "
                 f"in the same order (setting haploid: one line per haplotype)")


def labels(args):
    import tskit

    rows = read_poplabels(args.poplabels)
    check_counts(tskit.load(args.trees), len(rows), args.haploid, args.trees)
    rows, chosen = select(rows, args.targets, args.references, args.without, args.limit)
    with open(args.out_labels, "w") as f:
        print("ID GROUP SAMPLING_TIME INCLUDE", file=f)
        for row in rows:
            print(*row, file=f)
    ploidy = 1 if args.haploid else 2
    with open(args.out_targets, "w") as f:
        print("haplotype", "sample", "population", sep="\t", file=f)
        for i in chosen:
            for h in range(ploidy):
                print(ploidy * i + h, rows[i][0], rows[i][1], sep="\t", file=f)


def read_map(path):
    """[(position, cM/Mb, cM)] of a map in Relate's or HapMap's format."""
    rows = []
    with _open(path) as f:
        f.readline()
        for n, line in enumerate(f, 2):
            fields = line.split()
            if not fields:
                continue
            if len(fields) not in (3, 4):
                sys.exit(f"{path}:{n}: expected 3 columns (Relate) or 4 (HapMap)")
            position, rate, cm = fields[-3:]
            rows.append((int(float(position)), float(rate), float(cm)))
    if len(rows) < 2:
        sys.exit(f"{path}: fewer than two positions")
    if len({r[1] for r in rows[:-1]}) < 2:
        sys.exit(f"{path}: the recombination rate is constant. GhostCatcher filters trees "
                 f"by their local rate and drops those with the lowest rate, so a uniform "
                 f"map leaves no trees")
    return rows


def genetic_map(args):
    import tskit

    ts = tskit.load(args.trees)
    check_counts(ts, len(read_poplabels(args.labels)), args.haploid, args.trees)
    try:
        int(ts.edge(0).metadata.decode().rstrip("\x00").split(" ")[2])
    except (AttributeError, IndexError, ValueError):
        sys.exit(f"{args.trees}: the edges lack Relate's metadata (first and last SNP, "
                 f"mutations). GhostCatcher needs trees inferred by Relate and converted "
                 f"with relate_lib's Convert, not with RelateFileFormats. Give the .anc and "
                 f".mut files instead (settings anc and mut) to have them converted")
    rows = read_map(args.map)
    with open(args.out, "w") as f:
        print("Chromosome", "Position(bp)", "Rate(cM/Mb)", "Map(cM)", sep="\t", file=f)
        for i, (position, rate, cm) in enumerate(rows):
            # the last rate applies to nothing, and msprime wants it to be 0
            rate = rate if i < len(rows) - 1 else 0
            print(f"chr{args.number}", position, rate, cm, sep="\t", file=f)


def read_coal(path):
    """
    (row names, epoch starts, {(row, column name): rates}) of a .coal file.
    The row names are None when the rows are components: GhostCatcher's
    files, whose epochs end with inf.
    """
    with open(path) as f:
        names, epochs, *lines = [line.split() for line in f if line.strip()]
    components = epochs[-1] == "inf"
    epochs = [float(e) for e in epochs if e != "inf"]
    table = {}
    for fields in lines:
        values = [float(v) for v in fields[2:]]
        if len(values) != len(epochs):
            sys.exit(f"{path}: {len(values)} rates for {len(epochs)} epochs")
        table[int(fields[0]), names[int(fields[1])]] = values
    return (None if components else names), epochs, table


def analysis_epochs(years_per_generation, start_time, end_time, num_epochs):
    """Start of each epoch, in generations, as in ghost_catcher.py."""
    n = num_epochs - 1
    step = (end_time - start_time) / (n - 1)
    starts = [10 ** (start_time + i * step) / years_per_generation for i in range(n)]
    # GhostCatcher drops an epoch that starts before start_time, which rounding
    # could make the first one do
    starts[0] *= 1 + 1e-12
    return [0.0, *starts]


def regrid(values, old, new):
    """
    Rates in the epochs starting at `new`: averages, over time, of `values` in
    the epochs starting at `old`. Missing rates (nan) do not count.
    """
    ends_old, ends_new = [*old[1:], float("inf")], [*new[1:], float("inf")]
    out = []
    for a, b in zip(new, ends_new, strict=True):
        total = weight = 0.0
        for v, c, d in zip(values, old, ends_old, strict=True):
            overlap = min(b, d) - max(a, c)
            if b == float("inf"):  # the open last epoch: where it starts
                overlap = float(c <= a < d)
            if overlap > 0 and v == v:
                total, weight = total + v * overlap, weight + overlap
        out.append(total / weight if weight else float("nan"))
    return out


#: A rate no data could show: one coalescence in 1e12 generations.
NO_COALESCENCES = 1e-12


def rates(args):
    rows = read_poplabels(args.labels)
    with open(args.targets) as f:
        targets = {line.split("\t")[1] for line in list(f)[1:]}
    references = sorted({r[1] for r in rows if r[3]})
    # Coalescences among targets are ignored: a population that is there only
    # with targets needs no rates (0, because GhostCatcher fails on nan).
    needed = {r[1] for r in rows if r[3] and r[0] not in targets}
    epochs = analysis_epochs(args.years_per_generation, args.start_time, args.end_time,
                             args.num_epochs)
    estimated = dict(e.rsplit("=", 1) for e in args.estimated or [])
    result, missing = {}, []
    for i, source in enumerate(args.sources):
        path = args.file or estimated[source]
        row_names, old, table = read_coal(path)
        if row_names is None:
            components = len({k[0] for k in table})
            if components != (len(args.sources) if args.file else 1):
                sys.exit(f"{path}: rates of {components} components for "
                         f"{len(args.sources)} sources")
            row = i if args.file else 0
        elif source in row_names:
            row = row_names.index(source)
        else:
            sys.exit(f"{path}: no rates of source {source}")
        for reference in references:
            if reference not in needed:
                result[source, reference] = [0.0] * len(epochs)
            elif (row, reference) in table:
                result[source, reference] = regrid(table[row, reference], old, epochs)
            else:
                missing.append(f"{source} with {reference}")
    if missing:
        sys.exit(f"no coalescence rates of {', '.join(missing)}: add them, or leave the "
                 f"population out of the references")

    # GhostCatcher uses all but the first and last epoch. One coalescence in an
    # epoch with rate 0 would exclude the source, however short the data the
    # rate comes from: use a tenth of the smallest rate instead. GhostCatcher's
    # EM leaves tiny numbers (1e-17) where it means 0, see NO_COALESCENCES.
    inner = range(1, len(epochs) - 1)
    positive = [v[e] for v in result.values() for e in inner if v[e] > NO_COALESCENCES]
    if not positive:
        sys.exit("no coalescences between start_time and end_time")
    floor, replaced = min(positive) / 10, []
    for (source, reference), values in result.items():
        if reference in needed:
            for e in inner:
                if not values[e] > NO_COALESCENCES:
                    values[e] = floor
                    replaced.append(f"{source} with {reference}, epoch {e}")
            values[0], values[-1] = (v if v == v else 0.0 for v in (values[0], values[-1]))
    if replaced:
        print(f"no coalescences, rate set to {floor:.3g}: {'; '.join(replaced)}")

    names = [*references, *(s for s in args.sources if s not in references)]
    with open(args.out, "w") as f:
        print(*names, file=f)
        # GhostCatcher drops what follows the last space of this line
        print(*epochs, "", file=f)
        for source in args.sources:
            for reference in references:
                print(names.index(source), names.index(reference),
                      *result[source, reference], file=f)


def mask(args):
    numbers = dict(c.rsplit("=", 1) for c in args.chromosomes)
    # GhostCatcher compares the column with strings, so it must not be read
    # as integers: the first row, on no chromosome, prevents that.
    lines = ["chr\tstart\tend\tdescription", "none\t0\t0\tplaceholder"]
    used = 0
    with _open(args.regions) as f:
        for n, line in enumerate(f, 1):
            fields = line.rstrip("\n").split("\t")
            if not line.strip() or line.startswith("#"):
                continue
            if len(fields) < 3 or not (fields[1].isdigit() and fields[2].isdigit()):
                sys.exit(f"{args.regions}:{n}: expected chromosome, start, end "
                         f"(tab-separated, no header)")
            if fields[0] in numbers:
                used += 1
                name = fields[3] if len(fields) > 3 and fields[3] else "region"
                lines.append("\t".join([numbers[fields[0]], *fields[1:3], name]))
    if not used:
        sys.exit(f"{args.regions}: no regions on the analysis' chromosomes "
                 f"({', '.join(numbers)})")
    for name in ("real_data_mask.txt", "custom_real_data_mask.txt"):
        (Path(args.out_dir) / name).write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("labels")
    for name in ("trees", "poplabels", "out_labels", "out_targets"):
        p.add_argument(name)
    p.add_argument("--targets", nargs="+", required=True)
    p.add_argument("--references", nargs="+")
    p.add_argument("--without", nargs="+", default=[])
    p.add_argument("--limit", type=int)
    p.add_argument("--haploid", action="store_true")
    p.set_defaults(func=labels)
    p = sub.add_parser("map")
    for name in ("trees", "labels", "map", "number", "out"):
        p.add_argument(name)
    p.add_argument("--haploid", action="store_true")
    p.set_defaults(func=genetic_map)
    p = sub.add_parser("rates")
    for name in ("labels", "targets", "out"):
        p.add_argument(name)
    p.add_argument("--sources", nargs="+", required=True)
    origin = p.add_mutually_exclusive_group(required=True)
    origin.add_argument("--file")
    origin.add_argument("--estimated", nargs="+")
    p.add_argument("--years-per-generation", type=float, required=True)
    p.add_argument("--start-time", type=float, required=True)
    p.add_argument("--end-time", type=float, required=True)
    p.add_argument("--num-epochs", type=int, required=True)
    p.set_defaults(func=rates)
    p = sub.add_parser("mask")
    p.add_argument("regions")
    p.add_argument("out_dir")
    p.add_argument("chromosomes", nargs="+")
    p.set_defaults(func=mask)
    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
