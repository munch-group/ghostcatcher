# ghostcatcher

A gwf analysis module made from the munch-group-tool Copier template
(`.copier-answers.yml` records the version). It runs standalone (`gwf run` in
this folder, configured by `analyses.yml`) and as a git submodule of a parent
gwf project that lists it in its own `analyses.yml`.

## Files

- `ghostcatcher_workflow.py`: `SCHEMA` (the module's configuration) and
  `build(gwf, config, *, prefix, output_dir, run_prefix)`, which adds the
  targets and returns them as `{step: [targets]}`. The module's own code.
- `scripts/`: the programs targets run, in the pixi `tool` environment.
- `notebooks/`: the standard notebooks, run for every analysis in name order
  (`nb01_*.ipynb`, `nb02_*.ipynb`, ...; others are not run). `build()` says
  what each reads (`m.notebooks`). `nb01_summary` is in every module and
  gives `samples`, `populations`, `sexes`, `chromosomes`, `regions` and
  `parameters` the same names everywhere; keep it in step with SCHEMA.
  Kasper writes the rest and decides which other notebooks there are. They have
  their own environment, `notebooks/pixi.toml` and `pixi.lock`. See
  docs/developing.qmd.
- `workflow.py`, `_gwfmodule.py`, `tools/`, `.github/workflows/`:
  owned by the template. Do not edit them here; changes belong in
  munch-group-tool and arrive with `copier update`.
- `module.yml`: what the module does (summary, tasks, inputs, outputs, main
  settings, status), read to build the module catalogue. Keep it current
  when SCHEMA or the outputs change.
- `docs/`: Quarto site. Keep `configuration.qmd` and `outputs.qmd` in step
  with `SCHEMA` and the targets. A book with the same parts in every module;
  `pixi run docs` draws the front page's graph from the example (tools/gwf2dot.py).

## Rules (they keep results reproducible)

- `*_workflow.py` imports only the standard library, PyYAML and gwf: it runs
  in the parent project's Python. Analysis software goes in
  `[feature.tool.dependencies]` in pixi.toml and runs via `m.run` in specs.
- No work at import time, no global state, no mutable default arguments.
- Targets: `m.target_name(step, analysis)`, outputs only under `m.path(...)`,
  `working_dir=m.workdir` on every AnonymousTarget, and every spec starts
  with `m.stamp(<scripts and config files it reads>)`. Write to a temporary
  file and `mv` it into place last.
- No absolute paths in specs (gwf hashes spec text; moving the project must
  not rerun anything). Use `m.script()`, `m.file()`, `m.path()`.
- `build()` reads no input files, except those that decide which targets
  there are (a sample table): these with `m.table(path, read=...,
  analysis=name)`, and skip the analysis when it returns None (the workflow
  has yet to make the file). See docs/developing.qmd.
- Every configuration key is in `SCHEMA` with a description.
- External data: https, a versioned source, a sha256 check in the target.
- After changing pixi.toml: `pixi install --all`, commit pixi.lock. After
  changing notebooks/pixi.toml: `pixi install --manifest-path
  notebooks/pixi.toml`, commit notebooks/pixi.lock.

## GhostCatcher: what the targets work around

Checked in the source of v.1.0.0; check again when moving to a new release.

- Chromosomes are integers in file names and options (`chromosome_numbers`).
- Run without `--trees` (as `em` is, to save memory) it doubles the poplabels
  rows, so they must be per individual. With one row per haplotype (`haploid`)
  `em` passes the trees.
- Statistics are reused only when the settings they were made with match;
  otherwise they are silently recomputed and written over. Hence
  `_shared_args` for `stats` and `em`, and read-only pickles. The tree_stats
  pickle records no settings at all: `stats` always starts from an empty folder.
- The lists of regions to leave out are hardcoded for hg37 and hg38 and read
  from the program's own folder, hence `mask`'s copy of the program. A list
  whose chromosome column is all numbers matches nothing (integers compared
  with strings), hence the placeholder row.
- `ld_curve_dating.py` finds files by a glob that confuses haplotypes 2 and
  12, and averages haplotypes in place (see scripts/dating.py).
- Relate's own `RelateFileFormats` writes trees without the edge metadata
  GhostCatcher reads; relate_lib's `Convert` writes it. relate_lib has no
  releases, hence a commit, and its CMake build runs tests, hence
  scripts/build_convert.sh.
- With `--hmm False` the genetic positions it writes are window counts:
  collect.py takes cM from the map instead. The admixture time means nothing.
- `--load_gamma` alone does not fix the rates: the last iteration estimates
  them again without `--force_relate_gammas True`.
- It cannot read its own .coal files (`inf` at the end of the epochs), a
  missing rate (nan) makes the likelihood nan, and a rate of 0 excludes a
  component; its EM writes such zeros as 1e-17. `prepare.py rates` handles all.
- The targets' population is always among the references of a run. In
  supervised mode its rates are 0 and `--ignore_coal_between_targets` is set.
- On a NaN likelihood it starts pdb: stdin is /dev/null, so the job fails.

data/example/truth.tsv.gz has the true ancestry of the example: compare
`local_ancestry.tsv.gz` with it after changing the inference (AUC 0.97 for
`ghost`, 1.00 for `sampled` when supervised mode was added). The example is
too small for reliable dates, or for the cross-validation to find the ghost.

## Checks

    pixi run test            # unit tests
    pixi run smoke           # whole example workflow, local backend
    pixi run release-check   # both, in a fresh clone; before tagging

CI runs the unit tests and the smoke run. Releases are tags (vX.Y.Z). Kasper runs `pixi run release
<major|minor|patch>`: tools/release.sh runs release-check and commits the
new version in pixi.toml ("Release vX.Y.Z"; never edit that line by hand).
When main is pushed, the Tests workflow's release job
(tools/publish-release.sh) tags and releases it once the tests pass.

A module whose example is too slow for a smoke run gives the smoke task a
smaller configuration: `tools/smoke-run.sh <timeout> <config>`, which sets
`GWF_ANALYSES` (read by workflow.py; paths stay relative to the module).

Defining the workflow fails on uncommitted changes unless `GWF_ALLOW_DIRTY=1`
is set (the pixi tasks set it).

GWF reference: https://gwf.app/. In gwf 2.1, the local backend ignores
executors (hence `m.run`), `AnonymousTarget`'s default `working_dir` is "."
(the folder gwf was started from), spec hashes are off unless
`use_spec_hashes` is set (the template's `.gwfconf.json` sets it), and the
local backend's settings are `backend.local.port` / `backend.local.host`.
