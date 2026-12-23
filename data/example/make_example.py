"""
Simulate the small example data set in this folder with msprime.

A target population T (3 diploid individuals) and a reference R (6) split
2,000 generations ago; a ghost population G split from their ancestor 20,000
generations ago and contributed 30% of T's ancestry 800 generations ago.
Two chromosomes of 4 Mb with a variable recombination rate.

The true genealogies are written the way RelateFileFormats writes Relate's:
a tree every 10 kb with nodes of its own, and edge metadata 'first last
mutations' (the span over which the branch persists, and its number of
mutations). Writes, per chromosome:

- <chrom>.trees: the genealogies
- <chrom>.map: genetic map in Relate's format

and poplabels.txt (Relate's format), regions.bed (a region to leave out) and
truth.tsv.gz (haplotype, chrom, pos, ghost: 1 where the ancestry is G's).
Rerun with:

    pixi run --frozen -e tool python data/example/make_example.py data/example
"""

import gzip
import sys
from pathlib import Path

import msprime
import numpy as np
import tskit

SEED = 11
MUTATION_RATE = 1.25e-8
LENGTH = 4_000_000
CHROMOSOMES = ("chr1", "chr2")
STEP = 10_000        # one tree per STEP
MAP_STEP = 50_000
SAMPLES = {"T": 3, "R": 6}
ADMIXTURE, SPLIT, GHOST_SPLIT = 800, 2_000, 20_000


def demography():
    d = msprime.Demography()
    for name, size in (("T", 8_000), ("R", 8_000), ("G", 5_000), ("TR", 8_000),
                       ("T0", 8_000), ("ANC", 10_000)):
        d.add_population(name=name, initial_size=size)
    d.add_admixture(time=ADMIXTURE, derived="T", ancestral=["T0", "G"],
                    proportions=[0.7, 0.3])
    d.add_census(time=ADMIXTURE + 0.5)
    d.add_population_split(time=SPLIT, derived=["T0", "R"], ancestral="TR")
    d.add_population_split(time=GHOST_SPLIT, derived=["TR", "G"], ancestral="ANC")
    return d


def main(outdir):
    out = Path(outdir)
    n = 2 * sum(SAMPLES.values())
    truth = gzip.GzipFile(out / "truth.tsv.gz", "wb", mtime=0)
    truth.write(b"haplotype\tchrom\tpos\tghost\n")
    for k, chrom in enumerate(CHROMOSOMES):
        rng = np.random.default_rng(SEED + k)
        rates = np.round(rng.lognormal(-0.4, 0.9, LENGTH // MAP_STEP), 4)  # cM/Mb
        ends = np.arange(0, LENGTH + 1, MAP_STEP)
        cm = np.concatenate([[0], np.cumsum(rates * MAP_STEP / 1e6)])
        with open(out / f"{chrom}.map", "w") as f:
            print("pos COMBINED_rate Genetic_Map", file=f)
            for pos, rate, total in zip(ends, [*rates, 0], cm, strict=True):
                print(pos, rate, round(total, 6), file=f)

        ts = msprime.sim_ancestry(
            samples=SAMPLES, demography=demography(), random_seed=SEED + k,
            recombination_rate=msprime.RateMap(position=ends, rate=rates * 1e-8))
        ghost = [p.id for p in ts.populations() if p.metadata["name"] == "G"][0]
        times, populations = ts.nodes_time, ts.nodes_population

        tables = tskit.TableCollection(LENGTH)
        tables.edges.metadata_schema = tskit.MetadataSchema(None)
        for _ in range(n):
            tables.nodes.add_row(flags=tskit.NODE_IS_SAMPLE, time=0)
        simplified = ts.simplify()  # without the census nodes
        for left in range(0, LENGTH, STEP):
            pos = left + STEP // 2
            tree = simplified.at(pos)
            ids = {u: u for u in range(n)}
            for u in tree.nodes(order="timeasc"):
                if not tree.is_leaf(u):
                    ids[u] = tables.nodes.add_row(time=tree.time(u))
            for u in tree.nodes(order="timeasc"):
                if u == tree.root:
                    continue
                edge = simplified.edge(tree.edge(u))
                mutations = rng.poisson(MUTATION_RATE * (edge.right - edge.left)
                                        * tree.branch_length(u))
                tables.edges.add_row(
                    left, left + STEP, ids[tree.parent(u)], ids[u],
                    metadata=f"{int(edge.left)} {int(edge.right)} {mutations}".encode())
            census = ts.at(pos)
            for h in range(2 * SAMPLES["T"]):
                u = h
                while times[u] < ADMIXTURE + 0.5:
                    u = census.parent(u)
                truth.write(f"{h}\t{chrom}\t{left}\t{int(populations[u] == ghost)}\n".encode())
        tables.sort()
        tables.tree_sequence().dump(out / f"{chrom}.trees")
    truth.close()

    with open(out / "poplabels.txt", "w") as f:
        print("sample population group sex", file=f)
        for pop, count in SAMPLES.items():
            for i in range(count):
                print(f"{pop}i{i + 1}", pop, "example", "NA", file=f)
    (out / "regions.bed").write_text("chr1\t2000000\t2400000\tcentromere\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent)
