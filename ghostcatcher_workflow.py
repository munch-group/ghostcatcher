"""
ghostcatcher: ghost admixture and local ancestry with GhostCatcher as a gwf module

This file is the module's entry point. It defines `SCHEMA`, the
configuration the module accepts, and `build()`, which adds the module's
targets to a gwf Workflow. The standalone `workflow.py` and parent projects
both call `build()` through `_gwfmodule.workflow_from_yaml`, with the
module's section of an analyses.yml as `config`.

`install` unpacks the GhostCatcher release (checked against its sha256) once
per use of the module. Then, for each analysis, `labels` writes the
population labels and picks the target haplotypes, `mask` (with
`mask_regions`) gives the analysis a copy of the program that leaves those
regions out, and for each chromosome `map` checks the trees and converts the
genetic map and `stats` computes GhostCatcher's tree statistics. `em` infers
the components and local ancestry from all chromosomes together, once per
number of components, and `dating` fits admixture times to the result.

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

STEPS = ("install", "labels", "mask", "map", "stats", "em", "dating")

#: Default gwf options per step.
DEFAULT_RESOURCES = {
    "install": dict(cores=1, memory="1g", walltime="00:30:00"),
    "labels": dict(cores=1, memory="16g", walltime="00:30:00"),
    "mask": dict(cores=1, memory="1g", walltime="00:10:00"),
    "map": dict(cores=1, memory="16g", walltime="00:30:00"),
    "stats": dict(cores=1, memory="32g", walltime="24:00:00"),
    "em": dict(cores=1, memory="64g", walltime="48:00:00"),
    "dating": dict(cores=1, memory="16g", walltime="12:00:00"),
}

#: The GhostCatcher release used unless the configuration names another.
RELEASE = {
    "url": "https://github.com/MyersGroup/GhostCatcher/archive/refs/tags/v.1.0.0.tar.gz",
    "sha256": "c8b964eab5deebb243122297c8920a71c572b4debfc61c41a2b052523d6221b7",
    "archive": "downloads/GhostCatcher-v.1.0.0.tar.gz",
}

#: Files of GhostCatcher the targets use.
PROGRAMS = {"ghost_catcher": "ghost_catcher.py", "dating": "ld_curve_dating.py"}

#: Number given to the first chromosome whose name has none (chrX, ...).
UNNUMBERED = 101

_RESOURCES = {
    "type": "object", "additionalProperties": False,
    "properties": {step: gm.RESOURCES_SCHEMA for step in STEPS},
}

#: Settings given for the module as a whole and overridable per analysis.
_SETTINGS = {
    "num_clusters": {
        "type": "array", "items": {"type": "integer", "minimum": 2}, "minItems": 1,
        "default": [2],
        "description": "numbers of ancestry components to infer; one run of the EM "
                       "for each (--num_clusters)",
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

#: The module's configuration: one entry per analysis, plus module-wide
#: settings. Every key has a description; defaults are filled in.
SCHEMA = {
    "type": "object",
    "required": ["analyses"],
    "additionalProperties": False,
    "properties": {
        "release": {
            "type": "object", "additionalProperties": False,
            "default": dict(RELEASE),
            "description": "the GhostCatcher release to install",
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
        },
        **_SETTINGS,
        "resources": {**_RESOURCES,
                      "description": "gwf options per step for all analyses"},
        "analyses": {
            "type": "array", "minItems": 1,
            "items": {
                "type": "object",
                "required": ["name", "chromosomes", "trees", "genetic_map", "poplabels",
                             "targets"],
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
                    "trees": {"type": "string",
                              "description": "tree sequence inferred by Relate (the relate "
                                             "module's trees): " + _FILE_TEMPLATE},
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
                                       "are used; null uses all",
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


def _shared_args(settings, genome_build):
    """
    Options that `stats` and `em` must share: GhostCatcher recomputes
    statistics whose settings differ from the ones it is run with.
    """
    args = [f"--ypg {settings['years_per_generation']}",
            f"--start_time {settings['start_time']}",
            f"--end_time {settings['end_time']}",
            f"--num_epochs {settings['num_epochs']}",
            f"--masking_threshold {settings['masking_threshold']}",
            f"--force_build {settings['window_size']}",
            f"--seed {settings['random_seed']}"]
    if genome_build:
        args.append(f"--genome_build {genome_build}")
    if settings["ghost_catcher_args"]:
        args.append(settings["ghost_catcher_args"])
    return " ".join(args)


# ---------------------------------------------------------------------------
# Target templates
# ---------------------------------------------------------------------------

def install(m, release, directory, options):
    """Unpack the GhostCatcher release into `directory`, after checking its sha256."""
    tmp = f"{directory}.tmp"
    archive = shlex.quote(release["archive"])
    spec = f"""
{m.stamp()}
set -euo pipefail
rm -rf {tmp} && mkdir -p {tmp}/x
if [ -f {archive} ]; then
    cp {archive} {tmp}/archive.tar.gz
else
    {m.run} curl -fsSL --retry 3 -o {tmp}/archive.tar.gz {shlex.quote(release['url'])} || {{
        echo "could not download GhostCatcher; without network access, save the archive as" {archive} >&2
        exit 1; }}
fi
echo "{release['sha256']}  {tmp}/archive.tar.gz" | sha256sum -c -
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


def labels(m, trees, poplabels, analysis, directory, options):
    """GhostCatcher's population labels, and the table of target haplotypes."""
    script = m.script("prepare.py")
    out = {"poplabels": f"{directory}/poplabels.txt", "targets": f"{directory}/targets.tsv"}
    args = f"--targets {_quoted(analysis['targets'])}"
    if analysis["references"] is not None:
        args += f" --references {_quoted(analysis['references'])}"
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


def stats(m, programs, trees, chrom_map, labelled, number, directory, shared, options):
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
    return AnonymousTarget(
        inputs={"program": programs["ghost_catcher"], "trees": trees, "map": chrom_map,
                **labelled},
        outputs={"tree_stats": f"{directory}/run_tree_stats_chr{number}.pkl"},
        options=options, spec=spec, working_dir=m.workdir)


EM_OUTPUTS = {
    "local_ancestry": "local_ancestry.tsv.gz", "summary": "summary.tsv",
    "coal": "coal.txt", "coal_nohmm": "coal_nohmm.txt", "gamma": "gamma.npy",
    "props": "props.npy", "tadmix": "tadmix.npy", "loglikelihood": "loglikelihood.txt",
    "tau": "tau.txt", "log": "ghost_catcher.log",
}


def em(m, programs, trees, maps, statistics, labelled, numbers, clusters, is_haploid,
       directory, shared, settings, options):
    """
    ghost_catcher.py on the statistics of all chromosomes. `trees` ({name:
    file}) are read only for haploid samples: without trees, the program
    takes the labels to be of diploid individuals.
    """
    script = m.script("collect.py")
    tmp = f"{directory}.tmp"
    links = [f'ln -s "$(realpath {posixpath.dirname(s)})"/run_*.pkl {tmp}/raw/'
             for s in statistics]
    links += [f'ln -s "$(realpath {f})" {tmp}/raw/map{numbers[c]}.txt'
              for c, f in maps.items()]
    trees_arg, inputs = "", {"program": programs["ghost_catcher"], **labelled,
                             "maps": list(maps.values()), "statistics": statistics}
    if is_haploid:
        links += [f'ln -s "$(realpath {f})" {tmp}/raw/input{numbers[c]}.trees'
                  for c, f in trees.items()]
        trees_arg = f"--trees {tmp}/raw/input "
        inputs["trees"] = list(trees.values())
    links = "\n".join(links)
    moves = "\n".join(f"mv {tmp}/{f} {directory}/{f}" for f in EM_OUTPUTS.values())
    spec = f"""
{m.stamp(script)}
set -euo pipefail
export MPLBACKEND=Agg
rm -rf {tmp} && mkdir -p {tmp}/raw {directory}
{links}
{m.run} python {programs['ghost_catcher']} {trees_arg}--rec {tmp}/raw/map \\
    --chrs {','.join(str(n) for n in numbers.values())} \\
    --poplabels {labelled['poplabels']} --sample_id {_haplotypes(labelled['targets'])} \\
    --num_clusters {clusters} --num_iters {settings['num_iters']} \\
    --n_repeats {settings['n_repeats']} \\
    {shared} --output {tmp}/raw/run < /dev/null > {tmp}/ghost_catcher.log
{m.run} python {script} {tmp}/raw/run {labelled['targets']} {tmp} {_pairs(numbers)}
{moves}
rm -rf {tmp}
"""
    return AnonymousTarget(
        inputs=inputs, outputs={k: f"{directory}/{f}" for k, f in EM_OUTPUTS.items()},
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
# Entry point
# ---------------------------------------------------------------------------

def build(gwf, config, *, prefix=DEFAULT_PREFIX, output_dir=DEFAULT_OUTPUT_DIR,
          run_prefix=None):
    """
    Add this module's targets to `gwf` and return them as
    {step: [target, ...]}, for parents to depend on by name.

    Under {output_dir}: `install` unpacks GhostCatcher into
    software/ghostcatcher/. Per analysis A, in A/: `labels` (`poplabels`,
    `targets`: input/poplabels.txt, input/targets.tsv) and, with
    mask_regions, `mask` (code/). Per chromosome C with number N: `map`
    (`map`: input/map_chrN.txt) and `stats` (`tree_stats`: stats/C/). Per
    number of components K, in A/kK/: `em` (see EM_OUTPUTS) and, per model,
    `dating` (`table`, `figure`: dating_MODEL.tsv, .pdf).

    Target names: <prefix>_install, <prefix>_<step>_<A>[_<C>],
    <prefix>_em_<A>_k<K> and <prefix>_dating_<A>_k<K>_<MODEL>.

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

    for analysis in m.config["analyses"]:
        name = analysis["name"]
        settings = {key: analysis.get(key, m.config[key]) for key in _SETTINGS}
        haploid = analysis["haploid"]
        numbers = chromosome_numbers(analysis["chromosomes"])
        if settings["start_time"] >= settings["end_time"]:
            raise gm.ConfigError(f"{prefix}: analysis {name}: start_time must be "
                                 f"smaller than end_time")
        for key in ("num_clusters", "dating"):
            if len(set(settings[key])) != len(settings[key]):
                raise gm.ConfigError(f"{prefix}: analysis {name}: {key} must be unique")
        if analysis["genome_build"] and analysis["mask_regions"]:
            raise gm.ConfigError(f"{prefix}: analysis {name}: give genome_build or "
                                 f"mask_regions, not both")
        files = {}
        for key in ("trees", "genetic_map"):
            if len(numbers) > 1 and "{chrom}" not in analysis[key]:
                raise gm.ConfigError(f"{prefix}: analysis {name}: {key} needs {{chrom}} "
                                     f"in it with several chromosomes")
            files[key] = {c: analysis[key].replace("{chrom}", c) for c in numbers}

        first = files["trees"][analysis["chromosomes"][0]]
        labelled = add("labels", analysis, (name,), labels, first, analysis["poplabels"],
                       analysis, m.path(name, "input"))

        programs, build_name = installed, analysis["genome_build"]
        if analysis["mask_regions"]:
            programs = add("mask", analysis, (name,), mask, installed,
                           analysis["mask_regions"], numbers, m.path(name, "code"))
            build_name = "custom"
        shared = _shared_args(settings, build_name)

        maps, statistics = {}, []
        for chrom, number in numbers.items():
            trees = files["trees"][chrom]
            maps[chrom] = add(
                "map", analysis, (name, chrom), genetic_map, trees, labelled["poplabels"],
                files["genetic_map"][chrom], number, haploid,
                m.path(name, "input", f"map_chr{number}.txt"))["map"]
            statistics.append(add(
                "stats", analysis, (name, chrom), stats, programs, trees, maps[chrom],
                labelled, number, m.path(name, "stats", chrom), shared)["tree_stats"])

        for k in settings["num_clusters"]:
            result = add("em", analysis, (name, f"k{k}"), em, programs, files["trees"],
                         maps, statistics, labelled, numbers, k, haploid,
                         m.path(name, f"k{k}"), shared, settings)
            for mode in settings["dating"]:
                add("dating", analysis, (name, f"k{k}", mode), dating, programs,
                    result["local_ancestry"], numbers, mode, build_name, haploid,
                    m.path(name, f"k{k}", f"dating_{mode}"), settings["dating_args"])

    return dict(targets)
