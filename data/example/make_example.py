"""
Simulate the small example data set in this folder with msprime.

A target population T (3 diploid individuals) and a reference R (6) split
2,000 generations ago; a population G split from their ancestor 20,000
generations ago and contributed 30% of T's ancestry 800 generations ago.
D (6) is a sample of G's descendants, from 1,000 generations ago on. Without
D among the references G is a ghost; with D it is a sampled source.
Two chromosomes of 4 Mb with a variable recombination rate.

The true genealogies are written in Relate's format, one tree every 10 kb.
Two placeholder SNPs per tree mark its ends: only the number of mutations in
the .anc file is simulated. Writes, per chromosome:

- <chrom>.anc.gz, <chrom>.mut.gz: the genealogies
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

SEED = 11
MUTATION_RATE = 1.25e-8
LENGTH = 4_000_000
CHROMOSOMES = ("chr1", "chr2")
STEP = 10_000        # one tree per STEP
MAP_STEP = 50_000
SAMPLES = {"T": 3, "R": 6, "D": 6}
ADMIXTURE, D_SPLIT, SPLIT, GHOST_SPLIT = 800, 1_000, 2_000, 20_000


def demography():
    d = msprime.Demography()
    for name, size in (("T", 8_000), ("R", 8_000), ("D", 5_000), ("G", 5_000),
                       ("G0", 5_000), ("TR", 8_000), ("T0", 8_000), ("ANC", 10_000)):
        d.add_population(name=name, initial_size=size)
    d.add_admixture(time=ADMIXTURE, derived="T", ancestral=["T0", "G"],
                    proportions=[0.7, 0.3])
    d.add_census(time=ADMIXTURE + 0.5)
    d.add_population_split(time=D_SPLIT, derived=["D", "G"], ancestral="G0")
    d.add_population_split(time=SPLIT, derived=["T0", "R"], ancestral="TR")
    d.add_population_split(time=GHOST_SPLIT, derived=["TR", "G0"], ancestral="ANC")
    return d


def write_text(path, text):
    with gzip.GzipFile(path, "wb", mtime=0) as f:
        f.write(text.encode())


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

        n_trees = LENGTH // STEP
        anc = [f"NUM_HAPLOTYPES {n}", f"NUM_TREES {n_trees}"]
        mut = ["snp;pos_of_snp;dist;rs-id;tree_index;branch_indices;is_not_mapping;"
               "is_flipped;age_begin;age_end;ancestral_allele/alternative_allele;"]
        simplified = ts.simplify()  # without the census nodes
        for index, left in enumerate(range(0, LENGTH, STEP)):
            pos = left + STEP // 2
            tree = simplified.at(pos)
            # samples first, then the other nodes by age: the root is last
            nodes = [*range(n), *(u for u in tree.nodes(order="timeasc")
                                  if not tree.is_leaf(u))]
            ids = {u: i for i, u in enumerate(nodes)}
            fields = []
            for u in nodes[:-1]:
                edge = simplified.edge(tree.edge(u))
                mutations = rng.poisson(MUTATION_RATE * (edge.right - edge.left)
                                        * tree.branch_length(u))
                # the SNPs (two per tree) over which the branch persists
                first, last = int(edge.left // STEP), int((edge.right - 1) // STEP)
                fields.append(f"{ids[tree.parent(u)]}:({tree.branch_length(u):.5f} "
                              f"{mutations:.3f} {2 * first} {2 * last + 1})")
            fields.append("-1:(0.00000 0.000 0 0)")
            anc.append(f"{2 * index}: {' '.join(fields)} ")
            for i, snp in enumerate((left + 1, left + STEP - 1)):
                dist = (STEP - 2, 2)[i] if snp < LENGTH - 1 else 1
                mut.append(f"{2 * index + i};{snp};{dist};.;{index};0;0;0;0;"
                           f"{tree.branch_length(0):.5f};A/T;")
            census = ts.at(pos)
            for h in range(2 * SAMPLES["T"]):
                u = h
                while times[u] < ADMIXTURE + 0.5:
                    u = census.parent(u)
                truth.write(f"{h}\t{chrom}\t{left}\t{int(populations[u] == ghost)}\n".encode())
        write_text(out / f"{chrom}.anc.gz", "\n".join(anc) + "\n")
        write_text(out / f"{chrom}.mut.gz", "\n".join(mut) + "\n")
    truth.close()

    with open(out / "poplabels.txt", "w") as f:
        print("sample population group sex", file=f)
        for pop, count in SAMPLES.items():
            for i in range(count):
                print(f"{pop}i{i + 1}", pop, "example", "NA", file=f)
    (out / "regions.bed").write_text("chr1\t2000000\t2400000\tcentromere\n")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else Path(__file__).parent)
