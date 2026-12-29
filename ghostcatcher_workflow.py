"""
ghostcatcher: ghost admixture and local ancestry with GhostCatcher as a gwf module

This file is the module's entry point. It defines `SCHEMA`, the
configuration the module accepts, and `build()`, which adds the module's
targets to a gwf Workflow. The standalone `workflow.py` and parent projects
both call `build()` through `_gwfmodule.workflow_from_yaml`, with the
module's section of an analyses.yml as `config`.

`install` unpacks the GhostCatcher release and, for analyses that start from
Relate's .anc and .mut files, builds the converter of relate_lib (both checked
against their sha256). Then, for each analysis, `convert` makes tree sequences
of the .anc and .mut files, `labels` writes the population labels and picks the
target haplotypes, `mask` (with `mask_regions`) gives the analysis a copy of
the program that leaves those regions out, and for each chromosome `map` checks
the trees and converts the genetic map and `stats` computes GhostCatcher's tree
statistics. `em` infers the components and local ancestry from all chromosomes
together, once per number of components, and `dating` fits admixture times.

`mode: supervised` fixes the coalescence rates of the components to those of
the `sources`. Unless `rates` gives them, `rates_stats` and `rates` estimate
them from the same trees, with GhostCatcher and one component. `cross_validation`
adds `cv_stats`, `cv` and `cv_summary`, which compare numbers of components by
their likelihood on chromosomes left out of the fit.

Rules for this file (see the template's README for why):

- Import only the standard library, PyYAML and gwf here. This file runs in
  the parent project's Python; the analysis software belongs in the `tool`
  environment in pixi.toml and runs in the targets' specs via `m.run`.
- Do no work at import time, and keep no global state.
- Name targets with `m.target_name(step, analysis)` and write outputs only
  under `m.path(...)`.
- Give every AnonymousTarget `working_dir=m.workdir`. gwf's default, ".",
  is the folder gwf was started from, not the workflow's folder.
- Start every spec with `m.stamp(...)` of the scripts and configuration files
  it reads, so targets rerun when they change.
"""

import hashlib
import importlib.util
import posixpath
import re
import shlex
import sys
from collections import defaultdict
from pathlib import Path

from gwf import AnonymousTarget

COMPONENT_DIR = Path(__file__).parent.resolve()


def _helpers():
    """This module's own copy of _gwfmodule.py, under a name unique to it."""
    path = COMPONENT_DIR / "_gwfmodule.py"
    name = "_gwfmodule_" + hashlib.sha256(str(path).encode()).hexdigest()[:12]
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        sys.modules[name] = module
    return sys.modules[name]


gm = _helpers()

DEFAULT_PREFIX = "ghostcatcher"
DEFAULT_OUTPUT_DIR = "steps/ghostcatcher"

STEPS = ("install", "convert", "labels", "mask", "map", "rates_stats", "rates",
         "stats", "em", "dating", "cv_stats", "cv", "cv_summary")

#: Default gwf options per step.
DEFAULT_RESOURCES = {
    "install": dict(cores=1, memory="1g", walltime="00:30:00"),
    "convert": dict(cores=1, memory="16g", walltime="04:00:00"),
    "labels": dict(cores=1, memory="16g", walltime="00:30:00"),
    "mask": dict(cores=1, memory="1g", walltime="00:10:00"),
    "map": dict(cores=1, memory="16g", walltime="00:30:00"),
    "rates_stats": dict(cores=1, memory="32g", walltime="24:00:00"),
    "rates": dict(cores=1, memory="64g", walltime="24:00:00"),
    "stats": dict(cores=1, memory="32g", walltime="24:00:00"),
    "em": dict(cores=1, memory="64g", walltime="48:00:00"),
    "dating": dict(cores=1, memory="16g", walltime="12:00:00"),
    "cv_stats": dict(cores=1, memory="32g", walltime="24:00:00"),
    "cv": dict(cores=1, memory="64g", walltime="48:00:00"),
    "cv_summary": dict(cores=1, memory="1g", walltime="00:10:00"),
}

#: The GhostCatcher release used unless the configuration names another.
RELEASE = {
    "url": "https://github.com/MyersGroup/GhostCatcher/archive/refs/tags/v.1.0.0.tar.gz",
    "sha256": "c8b964eab5deebb243122297c8920a71c572b4debfc61c41a2b052523d6221b7",
    "archive": "downloads/GhostCatcher-v.1.0.0.tar.gz",
}

#: relate_lib, whose Convert writes the edge metadata GhostCatcher needs
#: (Relate's own RelateFileFormats does not). It has no releases: a commit.
RELATE_LIB = {
    "url": "https://github.com/leospeidel/relate_lib/archive/"
           "9a7e703d61d3c33196e0a53b94b5be31bf84d12a.tar.gz",
    "sha256": "c20b5ae0e1a3b8086c978b232c2216410b251f85591be4c9566751552f53de87",
    "archive": "downloads/relate_lib-9a7e703.tar.gz",
}

#: Files of GhostCatcher the targets use.
PROGRAMS = {"ghost_catcher": "ghost_catcher.py", "dating": "ld_curve_dating.py"}

#: Number given to the first chromosome whose name has none (chrX, ...).
UNNUMBERED = 101

_RESOURCES = {
    "type": "object", "additionalProperties": False,
    "properties": {step: gm.RESOURCES_SCHEMA for step in (*STEPS, "notebooks")},
}

#: Settings given for the module as a whole and overridable per analysis.
_SETTINGS = {
    "num_clusters": {
        "type": "array", "items": {"type": "integer", "minimum": 2}, "minItems": 1,
        "default": [2],
        "description": "numbers of ancestry components to infer; one run of the EM "
                       "for each (--num_clusters). Only in unsupervised mode: the "
                       "other modes have one per source or proportion",
    },
    "hmm": {
        "type": "boolean", "default": True,
        "description": "link neighbouring windows with an HMM (--hmm); false treats "
                       "them as independent, which GhostCatcher's authors recommend "
                       "for unsupervised runs on admixture over 1000 generations old",
    },
    "source_individuals": {
        "type": "integer", "minimum": 1, "default": 5,
        "description": "individuals of each source (haplotypes, if haploid) used to "
                       "estimate its coalescence rates in supervised mode",
    },
    "years_per_generation": {
        "type": "number", "minimum": 0.1, "default": 28,
        "description": "years per generation (--ypg); with start_time and end_time it "
                       "sets the epochs in generations",
    },
    "start_time": {
        "type": "number", "default": 4.5,
        "description": "end of the first epoch, log10 years (--start_time)",
    },
    "end_time": {
        "type": "number", "default": 6,
        "description": "start of the last epoch, log10 years (--end_time)",
    },
    "num_epochs": {
        "type": "integer", "minimum": 3, "default": 9,
        "description": "number of epochs (--num_epochs)",
    },
    "masking_threshold": {
        "type": "number", "minimum": 0, "maximum": 1, "default": 0.5,
        "description": "fraction of trees to leave out, those with the highest local "
                       "recombination rate (--masking_threshold)",
    },
    "window_size": {
        "type": "integer", "minimum": 1, "default": 10000,
        "description": "distance in bases between the positions analysed "
                       "(--force_build)",
    },
    "num_iters": {
        "type": "integer", "minimum": 1, "default": 200,
        "description": "iterations of the EM (--num_iters)",
    },
    "n_repeats": {
        "type": "integer", "minimum": 1, "default": 20,
        "description": "random starts of the EM; the best is continued (--n_repeats)",
    },
    "random_seed": {
        "type": "integer", "default": 2,
        "description": "--seed",
    },
    "dating": {
        "type": "array",
        "items": {"type": "string", "enum": ["1date", "2date", "continuous"]},
        "default": ["1date"],
        "description": "admixture models to date with ld_curve_dating.py: 1date, "
                       "2date, continuous; [] for none",
    },
    "ghost_catcher_args": {
        "type": "string", "default": "",
        "description": "further options for ghost_catcher.py, as given (used for the "
                       "statistics and the EM)",
    },
    "dating_args": {
        "type": "string", "default": "",
        "description": "further options for ld_curve_dating.py, as given",
    },
}

_FILE_TEMPLATE = ("path; '{chrom}' in it is replaced by each chromosome's "
                  "name, e.g. data/{chrom}.trees")


def _archive_schema(default, description):
    return {
        "type": "object", "additionalProperties": False, "default": dict(default),
        "description": description,
        "properties": {
            "url": {"type": "string", "description": "the source archive (.tar.gz)"},
            "sha256": {"type": "string", "pattern": r"^[0-9a-f]{64}$",
                       "description": "sha256 of the archive"},
            "archive": {"type": "string",
                        "description": "a copy of the archive to use instead of "
                                       "downloading, when it exists; relative to "
                                       "the folder gwf runs in"},
        },
        "required": ["url", "sha256", "archive"],
    }


#: The module's configuration: one entry per analysis, plus module-wide
#: settings. Every key has a description; defaults are filled in.
SCHEMA = {
    "type": "object",
    "required": ["analyses"],
    "additionalProperties": False,
    "properties": {
        "release": _archive_schema(RELEASE, "the GhostCatcher release to install"),
        "relate_lib": _archive_schema(RELATE_LIB, "the version of relate_lib whose "
                                                  "converter to build, for anc and mut"),
        **_SETTINGS,
        "resources": {**_RESOURCES,
                      "description": "gwf options per step for all analyses"},
        "notebooks": gm.NOTEBOOKS_SCHEMA,
        "analyses": {
            "type": "array", "minItems": 1,
            "items": {
                "type": "object",
                "required": ["name", "chromosomes", "genetic_map", "poplabels", "targets"],
                "additionalProperties": False,
                "properties": {
                    "name": {
                        "type": "string", "pattern": r"^[A-Za-z0-9_.-]+$",
                        "description": "label used in target names and output folders",
                    },
                    "chromosomes": {
                        "type": "array", "minItems": 1,
                        "items": {"type": "string", "pattern": r"^[A-Za-z0-9_.-]+$"},
                        "description": "chromosomes to analyse together, as named in "
                                       "the files",
                    },
                    "anc": {"type": ["string", "null"], "default": None,
                            "description": "Relate's genealogies, .anc or .anc.gz (the "
                                           "relate module's haplotypes_demog.anc.gz), "
                                           "given with mut: " + _FILE_TEMPLATE},
                    "mut": {"type": ["string", "null"], "default": None,
                            "description": "Relate's mutations, .mut or .mut.gz: "
                                           + _FILE_TEMPLATE},
                    "trees": {"type": ["string", "null"], "default": None,
                              "description": "instead of anc and mut: tree sequence made "
                                             "from them by relate_lib's Convert (not by "
                                             "RelateFileFormats, which leaves out what "
                                             "GhostCatcher needs): " + _FILE_TEMPLATE},
                    "genetic_map": {"type": "string",
                                    "description": "genetic map in Relate's or HapMap's "
                                                   "format: " + _FILE_TEMPLATE},
                    "poplabels": {
                        "type": "string",
                        "description": "population labels in Relate's or GhostCatcher's "
                                       "format, for the samples of the trees in their "
                                       "order",
                    },
                    "targets": {
                        "type": "array", "minItems": 1, "items": {"type": "string"},
                        "description": "populations or samples to infer local ancestry in",
                    },
                    "references": {
                        "type": ["array", "null"], "minItems": 1,
                        "items": {"type": "string"}, "default": None,
                        "description": "populations whose coalescences with the targets "
                                       "are used; null uses all (in supervised mode all "
                                       "but the targets' own)",
                    },
                    "mode": {
                        "type": "string", "default": "unsupervised",
                        "enum": ["unsupervised", "supervised", "fixed_proportions"],
                        "description": "what the EM estimates besides local ancestry: "
                                       "coalescence rates and proportions (unsupervised), "
                                       "proportions only, with the rates of sources "
                                       "(supervised), or rates only, with given "
                                       "proportions (fixed_proportions)",
                    },
                    "sources": {
                        "type": ["array", "null"], "minItems": 2,
                        "items": {"type": "string"}, "default": None,
                        "description": "supervised mode: the source populations, one "
                                       "component each, in this order",
                    },
                    "rates": {
                        "type": ["string", "null"], "default": None,
                        "description": "supervised mode: file with the coalescence rates "
                                       "of the sources, in the .coal format of Relate or "
                                       "GhostCatcher; null estimates them from the trees",
                    },
                    "proportions": {
                        "type": ["array", "null"], "minItems": 2,
                        "items": {"type": "number", "minimum": 0, "maximum": 1},
                        "default": None,
                        "description": "fixed_proportions mode: ancestry proportion of "
                                       "each component",
                    },
                    "cross_validation": {
                        "type": ["object", "null"], "default": None,
                        "additionalProperties": False,
                        "required": ["num_clusters", "test_chromosomes"],
                        "description": "compare numbers of components (unsupervised mode): "
                                       "fit on the other chromosomes, without the HMM, and "
                                       "compute the log-likelihood on test_chromosomes",
                        "properties": {
                            "num_clusters": {
                                "type": "array", "minItems": 2,
                                "items": {"type": "integer", "minimum": 1},
                                "description": "numbers of components to compare"},
                            "test_chromosomes": {
                                "type": "array", "minItems": 1, "items": {"type": "string"},
                                "description": "chromosomes left out of the fit"},
                        },
                    },
                    "haploid": {
                        "type": "boolean", "default": False,
                        "description": "the poplabels have one line per haplotype instead "
                                       "of one per diploid individual (e.g. chrX in males)",
                    },
                    "genome_build": {
                        "type": ["string", "null"], "enum": ["hg37", "hg38", None],
                        "default": None,
                        "description": "leave out GhostCatcher's centromere, telomere "
                                       "and HLA regions of this human assembly",
                    },
                    "mask_regions": {
                        "type": ["string", "null"], "default": None,
                        "description": "BED file of regions to leave out (centromeres, "
                                       "MHC, ...), for other genomes",
                    },
                    **{k: {kk: vv for kk, vv in v.items() if kk != "default"}
                       for k, v in _SETTINGS.items()},
                    "resources": {**_RESOURCES,
                                  "description": "gwf options per step for this analysis"},
                },
            },
        },
    },
}


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def chromosome_numbers(names):
    """
    {name: number}: GhostCatcher takes chromosomes as integers. chr7 and 7
    become 7; names without a number (chrX) are numbered from UNNUMBERED.
    """
    numbers, following = {}, UNNUMBERED
    for name in names:
        m = re.fullmatch(r"(?:chr)?0*([0-9]+)", name, re.IGNORECASE)
        if m:
            numbers[name] = int(m[1])
        else:
            numbers[name], following = following, following + 1
    if len(set(numbers.values())) != len(names):
        raise gm.ConfigError(f"chromosomes must be unique, and different as numbers: "
                             f"{', '.join(names)}")
    return numbers


def _quoted(values):
    return " ".join(shlex.quote(str(v)) for v in values)


def _pairs(numbers):
    return _quoted(f"{name}={number}" for name, number in numbers.items())


def _haplotypes(targets):
    """Shell: the haplotype numbers in the `labels` step's table of targets."""
    return f"$(awk 'NR > 1 {{print $1}}' {targets})"


def _shared_args(settings, genome_build, *extra):
    """
    Options that the statistics and the EM on them must share: GhostCatcher
    recomputes statistics whose settings differ from the ones it is run with.
    """
    args = [f"--ypg {settings['years_per_generation']}",
            f"--start_time {settings['start_time']}",
            f"--end_time {settings['end_time']}",
            f"--num_epochs {settings['num_epochs']}",
            f"--masking_threshold {settings['masking_threshold']}",
            f"--force_build {settings['window_size']}",
            f"--seed {settings['random_seed']}", *extra]
    if genome_build:
        args.append(f"--genome_build {genome_build}")
    if settings["ghost_catcher_args"]:
        args.append(settings["ghost_catcher_args"])
    return " ".join(args)


def _run_inputs(program, labelled, maps, statistics, trees):
    """
    Inputs of a run of ghost_catcher.py on finished statistics. `trees` is
    given only for haploid samples: without trees, the program takes the
    labels to be of diploid individuals.
    """
    inputs = {"program": program, **labelled, "maps": list(maps.values()),
              "statistics": list(statistics.values())}
    if trees:
        inputs["trees"] = [trees[c] for c in statistics]
    return inputs


def _link_inputs(folder, maps, statistics, trees, numbers):
    """Shell: put a run's statistics, maps (and trees) where it looks for them."""
    links = []
    for chrom, stats_file in statistics.items():
        n = numbers[chrom]
        links.append(f'ln -s "$(realpath {posixpath.dirname(stats_file)})"/run_*.pkl {folder}/')
        links.append(f'ln -s "$(realpath {maps[chrom]})" {folder}/map{n}.txt')
        if trees:
            links.append(f'ln -s "$(realpath {trees[chrom]})" {folder}/input{n}.trees')
    return "\n".join(links)


def _ghost_catcher(m, program, folder, labelled, chroms, numbers, trees, options):
    """Shell: ghost_catcher.py on the inputs linked in `folder`, output there too."""
    trees_arg = f"--trees {folder}/input " if trees else ""
    return f"""{m.run} python {program} {trees_arg}--rec {folder}/map \\
    --chrs {','.join(str(numbers[c]) for c in chroms)} \\
    --poplabels {labelled['poplabels']} --sample_id {_haplotypes(labelled['targets'])} \\
    {options} \\
    --output {folder}/run < /dev/null"""


# ---------------------------------------------------------------------------
# Target templates
# ---------------------------------------------------------------------------

def _fetch(m, release, tmp, name):
    """Shell: the archive of `release` as {tmp}/archive.tar.gz, checked."""
    archive = shlex.quote(release["archive"])
    return f"""rm -rf {tmp} && mkdir -p {tmp}/x
if [ -f {archive} ]; then
    cp {archive} {tmp}/archive.tar.gz
else
    {m.run} curl -fsSL --retry 3 -o {tmp}/archive.tar.gz {shlex.quote(release['url'])} || {{
        echo "could not download {name}; without network access, save the archive as" {archive} >&2
        exit 1; }}
fi
echo "{release['sha256']}  {tmp}/archive.tar.gz" | sha256sum -c -"""


def install(m, release, directory, options):
    """Unpack the GhostCatcher release into `directory`, after checking its sha256."""
    tmp = f"{directory}.tmp"
    spec = f"""
{m.stamp()}
set -euo pipefail
{_fetch(m, release, tmp, "GhostCatcher")}
# without its example (50 MB of trees) and the paper's own analyses
tar -xzf {tmp}/archive.tar.gz -C {tmp}/x --strip-components=1 \\
    --exclude='*/example' --exclude='*/src/analysis' --exclude='*/src/Rscripts'
rm -rf {directory}
mv {tmp}/x {directory}
rm -rf {tmp}
"""
    return AnonymousTarget(
        inputs=[], outputs={k: f"{directory}/{v}" for k, v in PROGRAMS.items()},
        options=options, spec=spec, working_dir=m.workdir)


def install_relate_lib(m, release, directory, options):
    """Compile relate_lib's Convert (scripts/build_convert.sh)."""
    script = m.script("build_convert.sh")
    tmp = f"{directory}.tmp"
    spec = f"""
{m.stamp(script)}
set -euo pipefail
{_fetch(m, release, tmp, "relate_lib")}
tar -xzf {tmp}/archive.tar.gz -C {tmp}/x --strip-components=1
{m.run} bash {script} {tmp}/x {tmp}/Convert
mkdir -p {directory}
mv {tmp}/x/LICENSE {directory}/LICENSE
mv {tmp}/Convert {directory}/Convert
rm -rf {tmp}
"""
    return AnonymousTarget(inputs=[], outputs={"convert": f"{directory}/Convert"},
                           options=options, spec=spec, working_dir=m.workdir)


def convert(m, program, anc, mut, output, options):
    """Relate's .anc and .mut -> tree sequence with edge metadata."""
    tmp = output[: -len(".trees")] + ".tmp"
    spec = f"""
{m.stamp()}
set -euo pipefail
mkdir -p $(dirname {output})
rm -f {tmp}.trees
{m.run} {program} --mode ConvertToTreeSequence --anc {anc} --mut {mut} -o {tmp}
mv {tmp}.trees {output}
"""
    return AnonymousTarget(inputs={"program": program, "anc": anc, "mut": mut},
                           outputs={"trees": output},
                           options=options, spec=spec, working_dir=m.workdir)


def labels(m, trees, poplabels, analysis, source, limit, directory, options):
    """
    GhostCatcher's population labels, and the table of target haplotypes: the
    analysis' targets, or up to `limit` individuals of the population `source`.
    """
    script = m.script("prepare.py")
    out = {"poplabels": f"{directory}/poplabels.txt", "targets": f"{directory}/targets.tsv"}
    args = f"--targets {_quoted([source] if source else analysis['targets'])}"
    if source:
        args += f" --limit {limit}"
    if analysis["references"] is not None:
        args += f" --references {_quoted(analysis['references'])}"
    if analysis["mode"] == "supervised":
        # not their own source: see `rates` in prepare.py
        args += f" --without {_quoted(analysis['targets'])}"
    if analysis["haploid"]:
        args += " --haploid"
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p {directory}
{m.run} python {script} labels {trees} {poplabels} \\
    {out['poplabels']}.tmp {out['targets']}.tmp {args}
mv {out['targets']}.tmp {out['targets']}
mv {out['poplabels']}.tmp {out['poplabels']}
"""
    return AnonymousTarget(inputs={"trees": trees, "poplabels": poplabels}, outputs=out,
                           options=options, spec=spec, working_dir=m.workdir)


def mask(m, programs, regions, numbers, directory, options):
    """
    A copy of GhostCatcher whose list of regions to leave out is `regions`:
    the program only looks for that list in its own folder.
    """
    script = m.script("prepare.py")
    source = posixpath.dirname(programs["ghost_catcher"])
    tmp = f"{directory}.tmp"
    spec = f"""
{m.stamp(script)}
set -euo pipefail
rm -rf {tmp} && mkdir -p $(dirname {directory})
cp -R {source} {tmp}
{m.run} python {script} mask {regions} {tmp}/real_data_mask {_pairs(numbers)}
rm -rf {directory}
mv {tmp} {directory}
"""
    return AnonymousTarget(
        inputs={**programs, "regions": regions},
        outputs={k: f"{directory}/{v}" for k, v in PROGRAMS.items()},
        options=options, spec=spec, working_dir=m.workdir)


def genetic_map(m, trees, poplabels, genetic_map, number, is_haploid, output, options):
    """Check one chromosome's trees; its genetic map in HapMap's format."""
    script = m.script("prepare.py")
    flag = " --haploid" if is_haploid else ""
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p $(dirname {output})
{m.run} python {script} map {trees} {poplabels} {genetic_map} {number} {output}.tmp{flag}
mv {output}.tmp {output}
"""
    return AnonymousTarget(
        inputs={"trees": trees, "poplabels": poplabels, "map": genetic_map},
        outputs={"map": output}, options=options, spec=spec, working_dir=m.workdir)


def stats(m, programs, trees, chrom_map, labelled, number, directory, shared, rates_file,
          options):
    """ghost_catcher.py --only_make_pickle_files: statistics of one chromosome."""
    tmp = f"{directory}.tmp"
    spec = f"""
{m.stamp()}
set -euo pipefail
export MPLBACKEND=Agg
[ ! -d {directory} ] || chmod -R u+w {directory}
rm -rf {tmp} {directory} && mkdir -p {tmp}
ln -s "$(realpath {trees})" {tmp}/input{number}.trees
{m.run} python {programs['ghost_catcher']} --only_make_pickle_files \\
    --trees {tmp}/input --rec {chrom_map[:-len(f'{number}.txt')]} --chrs {number} \\
    --poplabels {labelled['poplabels']} --sample_id {_haplotypes(labelled['targets'])} \\
    {shared} --output {tmp}/run < /dev/null
rm {tmp}/input{number}.trees
# read-only: the EM must use these files, not write new ones over them
chmod a-w {tmp}/run_*.pkl
mv {tmp} {directory}
"""
    inputs = {"program": programs["ghost_catcher"], "trees": trees, "map": chrom_map,
              **labelled}
    if rates_file:
        inputs["rates"] = rates_file
    return AnonymousTarget(
        inputs=inputs,
        outputs={"tree_stats": f"{directory}/run_tree_stats_chr{number}.pkl"},
        options=options, spec=spec, working_dir=m.workdir)


def rates(m, program, maps, statistics, trees, labelled, numbers, directory, shared,
          output, options):
    """
    Coalescence rates of one source population with every reference: those of
    a single component, over all chromosomes.
    """
    script = m.script("collect.py")
    tmp = f"{directory}.tmp"
    run = _ghost_catcher(m, program, tmp, labelled, statistics, numbers, trees,
                         f"--num_clusters 1 --num_iters 20 --n_repeats 1 {shared}")
    spec = f"""
{m.stamp(script)}
set -euo pipefail
export MPLBACKEND=Agg
rm -rf {tmp} && mkdir -p {tmp}
{_link_inputs(tmp, maps, statistics, trees, numbers)}
{run}
{m.run} python {script} coal {tmp}/run {labelled['targets']} {tmp}/coal
mv {tmp}/coal {output}
rm -rf {tmp}
"""
    return AnonymousTarget(
        inputs=_run_inputs(program, labelled, maps, statistics, trees),
        outputs={"coal": output}, options=options, spec=spec, working_dir=m.workdir)


def combine_rates(m, sources, files, given, labelled, settings, output, options):
    """The rates of all sources (or the file `given`) as GhostCatcher reads them."""
    script = m.script("prepare.py")
    origin = (f"--file {given}" if given else
              f"--estimated {_quoted(f'{s}={f}' for s, f in files.items())}")
    spec = f"""
{m.stamp(script)}
set -euo pipefail
mkdir -p $(dirname {output})
{m.run} python {script} rates {labelled['poplabels']} {labelled['targets']} {output}.tmp \\
    --years-per-generation {settings['years_per_generation']} \\
    --start-time {settings['start_time']} --end-time {settings['end_time']} \\
    --num-epochs {settings['num_epochs']} \\
    --sources {_quoted(sources)} {origin}
mv {output}.tmp {output}
"""
    return AnonymousTarget(
        inputs={**labelled, "rates": [given] if given else list(files.values())},
        outputs={"rates": output}, options=options, spec=spec, working_dir=m.workdir)


EM_OUTPUTS = {
    "local_ancestry": "local_ancestry.tsv.gz", "summary": "summary.tsv",
    "coal": "coal.txt", "coal_nohmm": "coal_nohmm.txt", "gamma": "gamma.npy",
    "props": "props.npy", "tadmix": "tadmix.npy", "loglikelihood": "loglikelihood.txt",
    "tau": "tau.txt", "log": "ghost_catcher.log",
}


def em(m, program, maps, statistics, trees, labelled, numbers, clusters, sources,
       rates_file, directory, shared, extra, settings, options):
    """ghost_catcher.py on the statistics of all chromosomes."""
    script = m.script("collect.py")
    tmp = f"{directory}.tmp"
    raw = f"{tmp}/raw"
    run = _ghost_catcher(
        m, program, raw, labelled, statistics, numbers, trees,
        f"--num_clusters {clusters} --num_iters {settings['num_iters']} "
        f"--n_repeats {settings['n_repeats']} \\\n    {shared}{extra}")
    flags = "" if settings["hmm"] else " --no-hmm"
    if trees:  # haploid samples
        flags += " --haploid"
    if sources:
        flags += f" --sources {_quoted(sources)}"
    moves = "\n".join(f"mv {tmp}/{f} {directory}/{f}" for f in EM_OUTPUTS.values())
    spec = f"""
{m.stamp(script)}
set -euo pipefail
export MPLBACKEND=Agg
rm -rf {tmp} && mkdir -p {raw} {directory}
{_link_inputs(raw, maps, statistics, trees, numbers)}
{run} > {tmp}/ghost_catcher.log
{m.run} python {script} run {raw}/run {labelled['targets']} {tmp} \\
    --chromosomes {_pairs(numbers)} --log {tmp}/ghost_catcher.log --maps {raw}/map{flags}
{moves}
rm -rf {tmp}
"""
    inputs = _run_inputs(program, labelled, maps, statistics, trees)
    if rates_file:
        inputs["rates"] = rates_file
    return AnonymousTarget(
        inputs=inputs, outputs={k: f"{directory}/{f}" for k, f in EM_OUTPUTS.items()},
        options=options, spec=spec, working_dir=m.workdir)


def cv(m, program, maps, statistics, trees, labelled, numbers, clusters, test, output,
       shared, settings, options):
    """
    Fit `clusters` components on all chromosomes but `test`, and compute the
    log-likelihood of each test chromosome with the fitted rates and
    proportions.
    """
    script = m.script("collect.py")
    tmp = output[: -len(".tsv")] + ".tmp"
    train = {c: f for c, f in statistics.items() if c not in test}
    fit = _ghost_catcher(m, program, f"{tmp}/fit", labelled, train, numbers, trees,
                         f"--num_clusters {clusters} --num_iters {settings['num_iters']} "
                         f"--n_repeats {settings['n_repeats']} \\\n    {shared}")
    scores = []
    for chrom in test:
        folder = f"{tmp}/test{numbers[chrom]}"
        one = {chrom: statistics[chrom]}
        run = _ghost_catcher(m, program, folder, labelled, one, numbers, trees,
                             f"--num_clusters {clusters} --load_gamma {tmp}/gamma.npy "
                             f"--load_props {tmp}/props.npy --force_relate_gammas True "
                             f"\\\n    {shared}")
        scores.append(f"""mkdir -p {folder}
{_link_inputs(folder, maps, one, trees, numbers)}
{run}
{m.run} python {script} score {folder}/run {labelled['targets']} {clusters} {chrom} >> {tmp}/table""")
    scores = "\n".join(scores)
    spec = f"""
{m.stamp(script)}
set -euo pipefail
export MPLBACKEND=Agg
rm -rf {tmp} && mkdir -p {tmp}/fit
{_link_inputs(f"{tmp}/fit", maps, train, trees, numbers)}
{fit}
{m.run} python {script} parameters {tmp}/fit/run {labelled['targets']} {tmp}
{scores}
mv {tmp}/table {output}
rm -rf {tmp}
"""
    return AnonymousTarget(
        inputs=_run_inputs(program, labelled, maps, statistics, trees),
        outputs={"scores": output}, options=options, spec=spec, working_dir=m.workdir)


def cv_summary(m, scores, output, options):
    """Log-likelihood per number of components, and the best."""
    script = m.script("collect.py")
    spec = f"""
{m.stamp(script)}
set -euo pipefail
{m.run} python {script} compare {' '.join(scores)} > {output}.tmp
mv {output}.tmp {output}
"""
    return AnonymousTarget(inputs={"scores": scores}, outputs={"table": output},
                           options=options, spec=spec, working_dir=m.workdir)


def dating(m, programs, ancestry, numbers, mode, genome_build, is_haploid, prefix,
           further, options):
    """ld_curve_dating.py: admixture times from the decay of coancestry."""
    script = m.script("dating.py")
    tmp = f"{prefix}.tmp"
    args = f"--mode {mode}"
    if genome_build:
        args += f" --genome-build {genome_build}"
    if is_haploid:
        args += " --haploid"
    if further:
        args += f" {further}"
    out = {"table": f"{prefix}.tsv", "figure": f"{prefix}.pdf"}
    spec = f"""
{m.stamp(script)}
set -euo pipefail
export MPLBACKEND=Agg
rm -rf {tmp} && mkdir -p {tmp}
{m.run} python {script} {programs['dating']} {ancestry} {tmp} {tmp}/table {tmp}/figure \\
    {args} --chromosomes {_pairs(numbers)}
mv {tmp}/figure {out['figure']}
mv {tmp}/table {out['table']}
rm -rf {tmp}
"""
    return AnonymousTarget(
        inputs={"program": programs["dating"], "ancestry": ancestry}, outputs=out,
        options=options, spec=spec, working_dir=m.workdir)


# ---------------------------------------------------------------------------
# Checks SCHEMA cannot express
# ---------------------------------------------------------------------------

#: Keys whose {chrom} is replaced by the chromosome.
_CHROM_KEYS = ("anc", "mut", "trees", "genetic_map")

#: The mode each of these keys belongs to.
_MODE_KEYS = {"sources": "supervised", "rates": "supervised",
              "proportions": "fixed_proportions", "cross_validation": "unsupervised"}


def _check(where, analysis, settings, numbers):
    def fail(message):
        raise gm.ConfigError(f"{where}: {message}")

    mode = analysis["mode"]
    if analysis["trees"] and (analysis["anc"] or analysis["mut"]):
        fail("give anc and mut, or trees, not both")
    if not analysis["trees"] and not (analysis["anc"] and analysis["mut"]):
        fail("give both anc and mut, or trees")
    for key in _CHROM_KEYS:
        if analysis[key] and len(numbers) > 1 and "{chrom}" not in analysis[key]:
            fail(f"{key} needs {{chrom}} in it with several chromosomes")
    if settings["start_time"] >= settings["end_time"]:
        fail("start_time must be smaller than end_time")
    if analysis["genome_build"] and analysis["mask_regions"]:
        fail("give genome_build or mask_regions, not both")
    for key, needed in _MODE_KEYS.items():
        if analysis[key] is not None and mode != needed:
            fail(f"{key} is for mode: {needed}")
    if mode == "supervised" and not analysis["sources"]:
        fail("mode: supervised needs sources")
    if mode == "fixed_proportions":
        if not analysis["proportions"]:
            fail("mode: fixed_proportions needs proportions")
        if abs(sum(analysis["proportions"]) - 1) > 1e-6:
            fail("proportions must sum to 1")
    validation = analysis["cross_validation"] or {}
    unique = {"num_clusters": settings["num_clusters"], "dating": settings["dating"],
              "sources": analysis["sources"] or [],
              "cross_validation: num_clusters": validation.get("num_clusters", []),
              "cross_validation: test_chromosomes": validation.get("test_chromosomes", [])}
    for key, values in unique.items():
        if len(set(values)) != len(values):
            fail(f"{key} must be unique")
    test = set(validation.get("test_chromosomes", []))
    if test - set(numbers):
        fail(f"test_chromosomes not in chromosomes: {', '.join(sorted(test - set(numbers)))}")
    if test and test == set(numbers):
        fail("cross_validation needs chromosomes besides the test_chromosomes")


# ---------------------------------------------------------------------------
# Entry point
# ---------------------------------------------------------------------------

def build(gwf, config, *, prefix=DEFAULT_PREFIX, output_dir=DEFAULT_OUTPUT_DIR,
          run_prefix=None):
    """
    Add this module's targets to `gwf` and return them as
    {step: [target, ...]}, for parents to depend on by name.

    Under {output_dir}: `install` unpacks GhostCatcher into
    software/ghostcatcher/ and builds software/relate_lib/Convert. Per
    analysis A, in A/: `convert` (`trees`: trees/C.trees, per chromosome C),
    `labels` (`poplabels`, `targets`: input/poplabels.txt, input/targets.tsv)
    and, with mask_regions, `mask` (code/). Per chromosome C with number N:
    `map` (`map`: input/map_chrN.txt) and `stats` (`tree_stats`: stats/C/).
    Per number of components K, in A/kK/: `em` (see EM_OUTPUTS) and, per
    model, `dating` (`table`, `figure`: dating_MODEL.tsv, .pdf). In
    supervised mode, per source S: `labels` (rates/S/), `rates_stats`
    (rates/S/stats/C/) and `rates` (`coal`: rates/S/coal.txt), and one more
    `rates` (`rates`: rates/rates.coal). With cross_validation: `cv_stats`
    (cv/stats/C/; not with hmm: false, whose `stats` serve), `cv` (`scores`:
    cv/kK.tsv) and `cv_summary` (`table`: cv/cross_validation.tsv).

    Target names: <prefix>_install, <prefix>_install_relate_lib,
    <prefix>_<step>_<A>[_<S>][_<C>], <prefix>_em_<A>_k<K>,
    <prefix>_dating_<A>_k<K>_<MODEL>, <prefix>_cv_<A>_k<K>.

    `notebooks` (`notebook`) runs the module's standard notebooks for each
    analysis: {output_dir}/notebooks/{analysis}/nb01_summary.ipynb, ...

    `config` is the module's section of analyses.yml (see SCHEMA). Target
    names start with `prefix`. `run_prefix` replaces the command prefix that
    runs the tools in this module's pixi `tool` environment.
    """
    m = gm.Module(COMPONENT_DIR, gwf, config, SCHEMA, prefix=prefix,
                  output_dir=output_dir, run_prefix=run_prefix)
    targets = defaultdict(list)

    def add(step, analysis, parts, template, *args):
        options = m.resources(step, analysis, **DEFAULT_RESOURCES[step])
        target = gwf.target_from_template(m.target_name(step, *parts),
                                          template(m, *args, options))
        targets[step].append(target)
        return target.outputs

    installed = add("install", None, (), install, m.config["release"],
                    m.path("software", "ghostcatcher"))
    if any(a["anc"] for a in m.config["analyses"]):
        converter = add("install", None, ("relate_lib",), install_relate_lib,
                        m.config["relate_lib"], m.path("software", "relate_lib"))

    def add_analysis(analysis):
        name = analysis["name"]
        settings = {key: analysis.get(key, m.config[key]) for key in _SETTINGS}
        numbers = chromosome_numbers(analysis["chromosomes"])
        _check(f"{prefix}: analysis {name}", analysis, settings, numbers)
        files = {key: {c: analysis[key].replace("{chrom}", c) for c in numbers}
                 for key in _CHROM_KEYS if analysis[key]}

        trees = files.get("trees")
        if not trees:
            trees = {c: add("convert", analysis, (name, c), convert,
                            converter["convert"], files["anc"][c], files["mut"][c],
                            m.path(name, "trees", f"{c}.trees"))["trees"]
                     for c in numbers}
        # read by the EM only for haploid samples (see _run_inputs)
        em_trees = trees if analysis["haploid"] else None

        def label(parts, source, *folder):
            return add("labels", analysis, (name, *parts), labels,
                       trees[analysis["chromosomes"][0]], analysis["poplabels"], analysis,
                       source, settings["source_individuals"], m.path(name, *folder))

        labelled = label((), None, "input")
        programs, build_name = installed, analysis["genome_build"]
        if analysis["mask_regions"]:
            programs = add("mask", analysis, (name,), mask, installed,
                           analysis["mask_regions"], numbers, m.path(name, "code"))
            build_name = "custom"
        program = programs["ghost_catcher"]
        maps = {c: add("map", analysis, (name, c), genetic_map, trees[c],
                       labelled["poplabels"], files["genetic_map"][c], n,
                       analysis["haploid"], m.path(name, "input", f"map_chr{n}.txt"))["map"]
                for c, n in numbers.items()}

        def statistics(step, parts, who, shared, rates_file, *folder):
            return {c: add(step, analysis, (name, *parts, c), stats, programs, trees[c],
                           maps[c], who, n, m.path(name, *folder, c), shared,
                           rates_file)["tree_stats"]
                    for c, n in numbers.items()}

        independent = _shared_args(settings, build_name, "--hmm False")
        sources, rates_file, extra = analysis["sources"], None, ""
        options = [] if settings["hmm"] else ["--hmm False"]
        clusters = settings["num_clusters"]
        if analysis["mode"] == "supervised":
            clusters = [len(sources)]
            estimated = {}
            for source in [] if analysis["rates"] else sources:
                who = label((source,), source, "rates", source)
                source_stats = statistics("rates_stats", (source,), who, independent, None,
                                          "rates", source, "stats")
                estimated[source] = add(
                    "rates", analysis, (name, source), rates, program, maps, source_stats,
                    em_trees, who, numbers, m.path(name, "rates", source, "run"),
                    independent, m.path(name, "rates", source, "coal.txt"))["coal"]
            rates_file = add("rates", analysis, (name,), combine_rates, sources, estimated,
                             analysis["rates"], labelled, settings,
                             m.path(name, "rates", "rates.coal"))["rates"]
            # the targets' own population is no source: ignore coalescences in it
            options += [f"--num_clusters {len(sources)} --load_gamma {rates_file}",
                        f"--groups {_quoted(sources)} --force_relate_gammas True",
                        "--ignore_coal_between_targets True"]
        elif analysis["mode"] == "fixed_proportions":
            clusters = [len(analysis["proportions"])]
            extra = f" --load_props '{' '.join(map(str, analysis['proportions']))}'"
        shared = _shared_args(settings, build_name, *options)

        fits, dates, compared = {}, {}, None
        main_stats = statistics("stats", (), labelled, shared, rates_file, "stats")
        for k in clusters:
            result = add("em", analysis, (name, f"k{k}"), em, program, maps, main_stats,
                         em_trees, labelled, numbers, k, sources, rates_file,
                         m.path(name, f"k{k}"), shared, extra, settings)
            fits[f"k{k}"] = result
            dates[f"k{k}"] = {}
            for model in settings["dating"]:
                dates[f"k{k}"][model] = add(
                    "dating", analysis, (name, f"k{k}", model), dating, programs,
                    result["local_ancestry"], numbers, model, build_name,
                    analysis["haploid"], m.path(name, f"k{k}", f"dating_{model}"),
                    settings["dating_args"])["table"]

        if analysis["cross_validation"]:
            cv_stats = main_stats if not settings["hmm"] else statistics(
                "cv_stats", (), labelled, independent, None, "cv", "stats")
            scores = [
                add("cv", analysis, (name, f"k{k}"), cv, program, maps, cv_stats, em_trees,
                    labelled, numbers, k, analysis["cross_validation"]["test_chromosomes"],
                    m.path(name, "cv", f"k{k}.tsv"), independent, settings)["scores"]
                for k in analysis["cross_validation"]["num_clusters"]]
            compared = add("cv_summary", analysis, (name,), cv_summary, scores,
                           m.path(name, "cv", "cross_validation.tsv"))["table"]

        targets["notebooks"] += m.notebooks(analysis, {
            "nb01_summary.ipynb": {
                "poplabels": analysis["poplabels"],
                "mask_regions": analysis["mask_regions"],
                **{key: {k: fit[key] for k, fit in fits.items()}
                   for key in ("local_ancestry", "summary", "coal")},
                "dating": dates, "cross_validation": compared},
        }, memory="4g", walltime="00:30:00")

    for analysis in m.config["analyses"]:
        add_analysis(analysis)
    return dict(targets)
