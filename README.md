# ghostcatcher

Ghost admixture and local ancestry from Relate genealogies with GhostCatcher

[GhostCatcher](https://github.com/MyersGroup/GhostCatcher) finds admixture
from unsampled ("ghost") populations in genealogies inferred by Relate, and
infers local ancestry, admixture proportions and coalescence rates of the
components without a reference genome for the ghost. The method, called
GhostBuster in the preprint, is described in Loya et al. 2026, *Genome-wide
genealogies reveal deep admixtures forming modern humans*
([doi:10.64898/2026.04.17.719197](https://doi.org/10.64898/2026.04.17.719197)):
cite it when you use this module. GhostCatcher is GPL-3 and is downloaded, not
included.

A [gwf](https://gwf.app/) analysis module made from the
[munch-group-tool](https://github.com/munch-group/munch-group-tool) template.
It runs on its own and as a git submodule of a larger gwf project, and its
results are reproducible from a commit: the environments are locked, specs
are stamped so targets rerun when scripts or environments change, and every
run records its provenance.

📖 Documentation: [munch-group.github.io/ghostcatcher](https://munch-group.github.io/ghostcatcher/)

## Run it on its own

```bash
pixi install --frozen
pixi run install-envs                  # the tool environment jobs run in
pixi run gwf config set backend slurm  # on a Slurm cluster
pixi run gwf run
```

Edit `analyses.yml` to choose the analyses. Outputs land in
`steps/ghostcatcher/`. `pixi run smoke` runs the whole workflow with the
local backend.

## Use it in a project

```bash
git submodule add https://github.com/munch-group/ghostcatcher.git modules/ghostcatcher
```

and list it in the project's `analyses.yml`:

```yaml
modules:
  ghostcatcher:
    path: modules/ghostcatcher
    analyses:
      - name: ghosts
        chromosomes: [chr1, chr2]
        anc: steps/relate/all/{chrom}/all/haplotypes_demog.anc.gz
        mut: steps/relate/all/{chrom}/all/haplotypes_demog.mut.gz
        genetic_map: data/maps/{chrom}.map
        poplabels: steps/relate/all/chr1/all/haplotypes.poplabels
        targets: [PopA]
```

See [docs/submodule.qmd](docs/submodule.qmd) for the parent project's files
and for references between modules.

## Develop

`ghostcatcher_workflow.py` (schema and targets), `scripts/`, `analyses.yml`,
`pixi.toml` and `test/` are yours; `workflow.py`, `_gwfmodule.py` and
`tools/` belong to the template. See [docs/developing.qmd](docs/developing.qmd).

```bash
pixi run test
pixi run smoke
pixi run lint            # and `pixi run format`
pixi run docs            # render the documentation site into docs/_build
pixi run commit          # commit staged changes with a message written by Claude
pixi run release-check   # the checks before a release
pixi run release minor   # checks, then commits the new version; push main and CI releases it
```

To release a version, run `pixi run release minor` (or `major`, `patch`, an
exact version) on `main` with everything committed. It runs the release
check and commits the new version in `pixi.toml` as "Release vX.Y.Z". Push
`main` (`git push`, or `walls push main` outside the box if walls boxes are
used in this folder) and that is all: once the tests
pass, the Tests workflow creates the tag and the GitHub release. The script
also prints how to move a parent project to the new version.
