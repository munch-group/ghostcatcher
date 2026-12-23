# Example data

`example/`: a small simulated data set for the example analysis in
`analyses.yml` and the smoke run. A target population T (3 diploid
individuals) with 30% ancestry from a population G, admixed
800 generations ago, and a reference population R (6 individuals) that split
from T 2,000 generations ago; G split from their ancestor 20,000 generations
ago. D (6 individuals) is a sample of a population that split from G 1,000
generations ago: the analysis `ghost` does without it, `sampled` uses it as a
source. Two chromosomes of 4 Mb with, for each, the true genealogies in
Relate's format (`.anc.gz`, `.mut.gz`) and a genetic map in Relate's format; and
`poplabels.txt`, `regions.bed` (an arbitrary region to leave out) and
`truth.tsv.gz`, the true local ancestry of the target haplotypes.
`example/make_example.py` made them with msprime (seeded; the command is in
its docstring).

Small example data belongs here, so that CI can run the whole workflow. Real
data does not: refer to it by path in analyses.yml, or download it in a
target that checks its sha256 (see the docs page on reproducibility).
