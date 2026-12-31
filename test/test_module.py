"""
Tests for the module's configuration and targets, and for _gwfmodule.

They build the workflow in a temporary folder (nothing runs). Run them with
`pixi run test`. Keep the tests of _gwfmodule as they are (they belong to the
template) and change the rest to fit your analysis.
"""

import contextlib
import gzip
import importlib.util
import json
import os
import subprocess
import sys
import warnings
from pathlib import Path

import pytest
import yaml
from gwf import Workflow

ROOT = Path(__file__).parent.parent.resolve()


def _load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


ENTRY = _load(ROOT / "ghostcatcher_workflow.py", "_test_entry")
gm = ENTRY.gm


@pytest.fixture(autouse=True)
def allow_dirty(monkeypatch):
    # Tests run on working trees with uncommitted changes.
    monkeypatch.setenv(gm.ALLOW_DIRTY_VAR, "1")


EXAMPLE = ROOT / "data/example"
PREPARE = ROOT / "scripts/prepare.py"
FILE_KEYS = ("anc", "mut", "trees", "genetic_map", "poplabels", "mask_regions")


def example_section():
    config = yaml.safe_load((ROOT / "analyses.yml").read_text())
    section = dict(config["modules"]["ghostcatcher"])
    for key in ("path", "output_dir", "run_prefix"):
        section.pop(key, None)
    # paths in a temporary working dir: point them back at the repository
    for analysis in section["analyses"]:
        for key in FILE_KEYS:
            if analysis.get(key):
                analysis[key] = str(ROOT / analysis[key])
    return section


def one_analysis(**changes):
    analysis = {
        "name": "a",
        "chromosomes": ["chr1"],
        "anc": str(EXAMPLE / "{chrom}.anc.gz"),
        "mut": str(EXAMPLE / "{chrom}.mut.gz"),
        "genetic_map": str(EXAMPLE / "{chrom}.map"),
        "poplabels": str(EXAMPLE / "poplabels.txt"),
        "targets": ["T"],
    }
    analysis.update(changes)
    return {"analyses": [analysis]}


def build(tmp_path, section=None, **kwargs):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        targets = ENTRY.build(gwf, section or example_section(),
                              prefix="mod", output_dir="steps/mod", **kwargs)
    return gwf, targets


@contextlib.contextmanager
def _nowarn():
    # e.g. "tool environment not installed" in a fresh checkout
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        yield


# -- this module ---------------------------------------------------------

def test_example_config_is_valid():
    gm.validate(example_section(), ENTRY.SCHEMA)


def test_targets_are_prefixed_and_write_under_output_dir(tmp_path):
    gwf, targets = build(tmp_path)
    assert set(targets) == {*ENTRY.STEPS, "notebooks"}
    per_chromosome = [f"mod_{step}_{name}" for step in ("convert", "map", "stats")
                      for name in ("ghost_chr1", "ghost_chr2", "sampled_chr1")]
    assert set(gwf.targets) == {
        *per_chromosome, "mod_install", "mod_install_relate_lib",
        "mod_labels_ghost", "mod_mask_ghost", "mod_em_ghost_k2", "mod_dating_ghost_k2_1date",
        "mod_cv_stats_ghost_chr1", "mod_cv_stats_ghost_chr2",
        "mod_cv_ghost_k1", "mod_cv_ghost_k2", "mod_cv_summary_ghost",
        "mod_labels_sampled", "mod_labels_sampled_R", "mod_labels_sampled_D",
        "mod_rates_stats_sampled_R_chr1", "mod_rates_stats_sampled_D_chr1",
        "mod_rates_sampled_R", "mod_rates_sampled_D", "mod_rates_sampled",
        "mod_em_sampled_k2", "mod_dating_sampled_k2_1date",
        "mod_notebooks_ghost_nb01_summary", "mod_notebooks_sampled_nb01_summary"}
    for target in gwf.targets.values():
        for path in target.flattened_outputs():
            assert (tmp_path / path).resolve().is_relative_to((tmp_path / "steps/mod").resolve())


def test_specs_run_in_tool_env_and_are_stamped(tmp_path):
    gwf, targets = build(tmp_path)
    for target in gwf.targets.values():
        if target in targets["notebooks"]:
            continue  # they have an environment of their own
        assert "run --frozen" in target.spec and "-e tool" in target.spec
        assert "pixi.lock sha256" in target.spec
    assert "collect.py sha256" in targets["em"][0].spec
    assert "dating.py sha256" in targets["dating"][0].spec


def test_specs_do_not_depend_on_location(tmp_path):
    # Specs must not contain the absolute path of the project, or gwf would
    # rerun everything when the project is moved or cloned elsewhere.
    gwf, targets = build(tmp_path)
    for target in gwf.targets.values():
        assert str(tmp_path) not in target.spec


def test_chromosome_numbers():
    assert ENTRY.chromosome_numbers(["chr1", "20", "chrX", "chr03", "chrY"]) == {
        "chr1": 1, "20": 20, "chrX": 101, "chr03": 3, "chrY": 102}
    for names in (["chr1", "1"], ["chr1", "chr1"]):
        with pytest.raises(gm.ConfigError, match="unique"):
            ENTRY.chromosome_numbers(names)


def test_stats_and_em_share_settings(tmp_path):
    gwf, targets = build(tmp_path, one_analysis(
        years_per_generation=11, masking_threshold=0.3, num_clusters=[2, 3],
        ghost_catcher_args="--mut_scaling False"))
    assert len(targets["stats"]) == 1 and len(targets["em"]) == 2
    for target in targets["stats"] + targets["em"]:
        assert "--ypg 11 " in target.spec
        assert "--masking_threshold 0.3 " in target.spec
        assert "--mut_scaling False" in target.spec
    assert "--num_clusters 3 " in targets["em"][1].spec
    assert "mod_dating_a_k3_1date" in gwf.targets


def test_trees_are_given_to_the_em_only_for_haploid_samples(tmp_path):
    gwf, targets = build(tmp_path / "d", one_analysis())
    assert "--trees" not in targets["em"][0].spec
    gwf, targets = build(tmp_path / "h", one_analysis(haploid=True))
    assert "--trees" in targets["em"][0].spec
    assert "--haploid" in targets["labels"][0].spec
    assert "--haploid" in targets["dating"][0].spec


def test_regions_to_leave_out(tmp_path):
    gwf, targets = build(tmp_path / "none", one_analysis())
    assert "mask" not in targets and "--genome_build" not in targets["em"][0].spec
    gwf, targets = build(tmp_path / "human", one_analysis(genome_build="hg38"))
    assert "--genome_build hg38" in targets["stats"][0].spec
    gwf, targets = build(tmp_path / "bed", one_analysis(
        mask_regions=str(EXAMPLE / "regions.bed")))
    for step in ("stats", "em"):
        assert "steps/mod/a/code/ghost_catcher.py" in targets[step][0].spec
        assert "--genome_build custom" in targets[step][0].spec
    assert "--genome-build custom" in targets["dating"][0].spec


def test_trees_replace_anc_and_mut(tmp_path):
    gwf, targets = build(tmp_path, one_analysis(anc=None, mut=None, trees="{chrom}.trees"))
    assert "convert" not in targets and len(targets["install"]) == 1
    assert targets["stats"][0].inputs["trees"] == "chr1.trees"


def test_supervised_mode(tmp_path):
    gwf, targets = build(tmp_path / "estimated", one_analysis(
        mode="supervised", sources=["R", "D"], num_clusters=[2, 3]))
    assert len(targets["em"]) == 1
    rates = targets["rates"][-1].outputs["rates"]
    for target in targets["stats"] + targets["em"]:
        assert f"--load_gamma {rates} " in target.spec and target.inputs["rates"] == rates
        assert "--groups R D --force_relate_gammas True" in target.spec
        assert "--ignore_coal_between_targets True" in target.spec
    for target in targets["rates_stats"]:
        assert "--load_gamma" not in target.spec
    assert "--targets D --limit 5 --without T" in targets["labels"][-1].spec
    assert "--sources R D" in targets["em"][0].spec
    gwf, targets = build(tmp_path / "given", one_analysis(
        mode="supervised", sources=["R", "D"], rates="my.coal"))
    assert "rates_stats" not in targets and len(targets["rates"]) == 1
    assert targets["rates"][0].inputs["rates"] == ["my.coal"]


def test_fixed_proportions(tmp_path):
    gwf, targets = build(tmp_path, one_analysis(
        mode="fixed_proportions", proportions=[0.7, 0.2, 0.1]))
    assert "mod_em_a_k3" in gwf.targets
    assert "--load_props '0.7 0.2 0.1'" in targets["em"][0].spec
    assert "--load_props" not in targets["stats"][0].spec


def test_without_hmm(tmp_path):
    validation = {"num_clusters": [2, 3], "test_chromosomes": ["chr2"]}
    changes = {"chromosomes": ["chr1", "chr2"], "cross_validation": validation}
    gwf, targets = build(tmp_path / "off", one_analysis(hmm=False, **changes))
    assert "cv_stats" not in targets
    for target in targets["stats"] + targets["em"] + targets["cv"]:
        assert "--hmm False" in target.spec
    assert "--no-hmm" in targets["em"][0].spec
    gwf, targets = build(tmp_path / "on", one_analysis(**changes))
    assert len(targets["cv_stats"]) == 2
    for target in targets["stats"] + targets["em"]:
        assert "--hmm False" not in target.spec and "--no-hmm" not in target.spec
    assert "--hmm False" in targets["cv"][0].spec


def test_no_dating(tmp_path):
    gwf, targets = build(tmp_path, one_analysis(dating=[]))
    assert "dating" not in targets


@pytest.mark.parametrize("changes, message", [
    ({"windowsize": 5}, "unknown key 'windowsize'"),
    ({"dating": ["3date"]}, "is not one of"),
    ({"num_clusters": [1]}, "less than 2"),
    ({"num_clusters": [2, 2]}, "num_clusters must be unique"),
    ({"start_time": 6}, "start_time must be"),
    ({"genome_build": "hg38", "mask_regions": "x.bed"}, "not both"),
    ({"chromosomes": ["chr1", "chr2"], "anc": "one.anc"}, "anc needs {chrom}"),
    ({"trees": "x.trees"}, "not both"),
    ({"mut": None}, "both anc and mut"),
    ({"mode": "supervised"}, "needs sources"),
    ({"sources": ["R", "D"]}, "sources is for mode: supervised"),
    ({"mode": "fixed_proportions"}, "needs proportions"),
    ({"mode": "fixed_proportions", "proportions": [0.5, 0.4]}, "sum to 1"),
    ({"cross_validation": {"num_clusters": [2, 3], "test_chromosomes": ["chr1"]}},
     "besides the test_chromosomes"),
    ({"cross_validation": {"num_clusters": [2, 3], "test_chromosomes": ["chr9"]}},
     "not in chromosomes: chr9"),
])
def test_bad_configuration_is_rejected(tmp_path, changes, message):
    with pytest.raises(gm.ConfigError, match=message):
        build(tmp_path, one_analysis(**changes))


def test_duplicate_analysis_names_are_rejected(tmp_path):
    section = one_analysis()
    section["analyses"] *= 2
    with pytest.raises(gm.ConfigError, match="unique"):
        build(tmp_path, section)


def test_records_are_written(tmp_path):
    build(tmp_path)
    out = tmp_path / "steps/mod"
    assert (out / "config.yml").exists()
    assert (out / "provenance.json").exists()
    history = (out / "provenance-history.jsonl").read_text().splitlines()
    build(tmp_path)  # unchanged: no new history line
    assert (out / "provenance-history.jsonl").read_text().splitlines() == history


# -- scripts -------------------------------------------------------------

prepare = _load(PREPARE, "_test_prepare")


def test_poplabels_formats(tmp_path):
    relate = tmp_path / "relate.txt"
    relate.write_text("sample population group sex\na A x NA\nb B x NA\n")
    native = tmp_path / "native.txt"
    native.write_text("ID GROUP SAMPLING_TIME INCLUDE\na A 0 1\nb B 1500 0\n")
    assert prepare.read_poplabels(relate) == [("a", "A", "0", True), ("b", "B", "0", True)]
    assert prepare.read_poplabels(native) == [("a", "A", "0", True), ("b", "B", "1500", False)]
    relate.write_text("a A x NA\n")
    with pytest.raises(SystemExit, match="first line"):
        prepare.read_poplabels(relate)


def test_select_targets_and_references():
    rows = [("a", "A", "0", True), ("b", "B", "0", True), ("c", "C", "0", True),
            ("d", "B", "0", True)]
    out, chosen = prepare.select(rows, ["A"], None)
    assert chosen == [0] and [r[3] for r in out] == [1, 1, 1, 1]
    out, chosen = prepare.select(rows, ["d"], ["C"])
    assert chosen == [3] and [r[3] for r in out] == [0, 0, 1, 1]
    with pytest.raises(SystemExit, match="nobody"):
        prepare.select(rows, ["nobody"], None)
    with pytest.raises(SystemExit, match="no reference"):
        prepare.select(rows, ["A"], ["A"])


def test_select_source_individuals():
    rows = [("a", "A", "0", True), ("b", "B", "0", True), ("c", "B", "0", True),
            ("d", "T", "0", True), ("e", "B", "0", True)]
    out, chosen = prepare.select(rows, ["B"], None, ["T", "b"], 1)
    assert chosen == [2] and [r[3] for r in out] == [1, 0, 1, 0, 1]
    # the targets themselves are not left out
    out, chosen = prepare.select(rows, ["T"], None, ["T"])
    assert chosen == [3] and [r[3] for r in out] == [1, 1, 1, 1, 1]
    with pytest.raises(SystemExit, match="no samples of T"):
        prepare.select(rows, ["T"], None, ["d"])


def test_regrid_averages_over_time():
    inf_epochs = [0, 10, 20]
    assert prepare.regrid([1, 2, 3], inf_epochs, inf_epochs) == [1, 2, 3]
    assert prepare.regrid([1, 2, 3], inf_epochs, [0, 15, 25]) == pytest.approx(
        [(10 * 1 + 5 * 2) / 15, (5 * 2 + 5 * 3) / 10, 3])
    assert prepare.regrid([float("nan"), 2, 3], inf_epochs, [0, 15, 25])[0] == 2


def _rates(tmp_path, coal):
    (tmp_path / "in.coal").write_text(coal)
    (tmp_path / "labels.txt").write_text(
        "ID GROUP SAMPLING_TIME INCLUDE\nr R 0 1\nd D 0 1\nt T 0 1\n")
    (tmp_path / "targets.tsv").write_text(
        "haplotype\tsample\tpopulation\n4\tt\tT\n5\tt\tT\n")
    done = subprocess.run(
        [sys.executable, str(PREPARE), "rates", str(tmp_path / "labels.txt"),
         str(tmp_path / "targets.tsv"), str(tmp_path / "out.coal"), "--sources", "R", "D",
         "--years-per-generation", "10", "--start-time", "3", "--end-time", "5",
         "--num-epochs", "4", "--file", str(tmp_path / "in.coal")],
        capture_output=True, text=True)
    if done.returncode:
        return done.stderr
    names, epochs, *lines = (tmp_path / "out.coal").read_text().splitlines()
    return names, epochs, {tuple(v.split()[:2]): [float(x) for x in v.split()[2:]]
                           for v in lines}


def test_rates_from_relate_and_ghostcatcher(tmp_path):
    relate = ("D R\n0 100 1000 10000 \n0 0 9 1 2 3\n0 1 9 4 1e-17 6\n1 0 9 4 5 6\n1 1 9 7 8 9\n")
    names, epochs, table = _rates(tmp_path, relate)
    assert names == "D R T"
    # what ghost_catcher.py makes of the line of epochs
    assert [float(e) for e in epochs.split(" ")[:-1]] == pytest.approx([0, 100, 1000, 10000])
    assert table["1", "0"] == pytest.approx([9, 4, 5, 6])   # R with D
    assert table["0", "0"] == pytest.approx([9, 1, 2, 3])
    assert table["0", "1"] == pytest.approx([9, 4, 0.1, 6])  # no rate of 0
    assert table["1", "2"] == [0, 0, 0, 0]  # the targets' own population
    # component 0 is the first source, R
    components = "D R\n0 100 1000 10000 inf \n0 0 9 4 5 6\n0 1 9 7 8 9\n1 0 9 1 2 3\n1 1 9 4 1 6\n"
    assert _rates(tmp_path, components)[2]["1", "0"] == pytest.approx([9, 4, 5, 6])
    assert "no rates of source R" in _rates(tmp_path, relate.replace("D R", "D Q"))


def test_genetic_map_formats(tmp_path):
    relate = tmp_path / "relate.map"
    relate.write_text("pos COMBINED_rate Genetic_Map\n1 0.5 0\n1001 2 0.0005\n2001 0 0.0025\n")
    hapmap = tmp_path / "hapmap.txt.gz"
    with gzip.open(hapmap, "wt") as f:
        f.write("Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\n"
                "chr1\t1\t0.5\t0\nchr1\t1001\t2\t0.0005\nchr1\t2001\t0\t0.0025\n")
    assert prepare.read_map(relate) == prepare.read_map(hapmap) == [
        (1, 0.5, 0), (1001, 2, 0.0005), (2001, 0, 0.0025)]
    relate.write_text("pos COMBINED_rate Genetic_Map\n1 1 0\n1001 1 0.001\n2001 0 0.002\n")
    with pytest.raises(SystemExit, match="constant"):
        prepare.read_map(relate)


def test_mask_regions(tmp_path):
    bed = tmp_path / "r.bed"
    bed.write_text("chr1\t10\t20\tcentromere\nchrX\t5\t9\nchr7\t1\t2\n")
    command = [sys.executable, str(PREPARE), "mask", str(bed), str(tmp_path)]
    subprocess.run([*command, "chr1=1", "chrX=101"], check=True)
    for name in ("real_data_mask.txt", "custom_real_data_mask.txt"):
        assert (tmp_path / name).read_text().splitlines() == [
            "chr\tstart\tend\tdescription", "none\t0\t0\tplaceholder",
            "1\t10\t20\tcentromere", "101\t5\t9\tregion"]
    failed = subprocess.run([*command, "chr2=2"], capture_output=True, text=True)
    assert failed.returncode and "no regions" in failed.stderr


def test_parse_dating_output():
    dating = _load(ROOT / "scripts/dating.py", "_test_dating")
    text = ("Running...\nBlock: 3, t_admix1: 41.5\n"
            "Overall, t_admix1: 40.0 t_admix2: 1e3, mu: 0.2, negloglike: -12.5\n")
    assert dating.parse(text) == [
        {"block": "3", "t_admix1": "41.5"},
        {"block": "all", "t_admix1": "40.0", "t_admix2": "1e3", "mu": "0.2",
         "negloglike": "-12.5"}]


# -- _gwfmodule (template) -----------------------------------------------

def test_validate_fills_defaults_and_reports_all_errors():
    schema = {"type": "object", "required": ["a"],
              "properties": {"a": {"type": "integer", "minimum": 1},
                             "b": {"type": "string", "default": "x"}},
              "additionalProperties": False}
    assert gm.validate({"a": 2}, schema) == {"a": 2, "b": "x"}
    with pytest.raises(gm.ConfigError) as e:
        gm.validate({"a": 0, "c": 1}, schema)
    assert "less than 1" in str(e.value) and "unknown key 'c'" in str(e.value)
    with pytest.raises(gm.ConfigError, match="expected integer"):
        gm.validate({"a": True}, schema)


def test_write_if_changed(tmp_path):
    p = tmp_path / "f.txt"
    assert gm.write_if_changed(p, "a")
    assert not gm.write_if_changed(p, "a")
    assert gm.write_if_changed(p, "b")


def test_stamp_changes_with_content(tmp_path):
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(ROOT, gwf, {}, {"type": "object"}, prefix="x", output_dir="out")
    f = tmp_path / "script.py"
    f.write_text("print(1)")
    before = m.stamp(f)
    f.write_text("print(2)")
    assert m.stamp(f) != before


def test_dirty_repository_is_refused(tmp_path, monkeypatch):
    monkeypatch.delenv(gm.ALLOW_DIRTY_VAR)
    state = {"dirty": True, "changes": [" M file.py"]}
    with pytest.raises(gm.DirtyRepositoryError):
        gm._check_clean("Module x", state)
    gm._check_clean("Module x", {"dirty": False, "changes": []})


def test_target_name_is_valid():
    assert gm.target_name("my-mod", "gc", "a b") == "my_mod_gc_a_b"
    assert gm.target_name("1x") == "_1x"


def test_workflow_from_yaml_with_references(tmp_path):
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump({
        "modules": {
            "first": {"path": str(ROOT), **one_analysis()},
            "second": {"path": str(ROOT), "output_dir": "steps/second",
                       **one_analysis(name="b", poplabels="@first:labels/a:poplabels")},
        }}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    poplabels = targets["first"]["labels"][0].outputs["poplabels"]
    assert targets["second"]["labels"][0].inputs["poplabels"] == poplabels
    assert "first_em_a_k2" in gwf.targets and "second_em_b_k2" in gwf.targets


def test_bad_reference_is_reported():
    with pytest.raises(gm.ConfigError, match="no module"):
        gm.resolve_refs("@nope:gc", {})
    assert gm.resolve_refs("@@literal", {}) == "@literal"


def test_workflow_from_yaml_with_root(tmp_path):
    # e.g. a smoke-run configuration in a subfolder (GWF_ANALYSES), whose
    # paths are relative to the workflow folder
    (tmp_path / "smoke").mkdir()
    (tmp_path / "smoke/analyses.yml").write_text(yaml.safe_dump({
        "modules": {"m": {"path": str(ROOT), "output_dir": "steps/m",
                          **one_analysis()}}}))
    with _nowarn():
        gwf, targets = gm.workflow_from_yaml(tmp_path / "smoke/analyses.yml",
                                             root=tmp_path)
    assert gwf.working_dir == str(tmp_path)
    assert (tmp_path / "steps/m/provenance.json").exists()


def summary_params(tmp_path, analysis="ghost"):
    return json.loads((tmp_path / f"steps/mod/notebooks/{analysis}/nb01_summary.json").read_text())


def test_summary_notebook(tmp_path):
    gwf, targets = build(tmp_path)
    inputs = summary_params(tmp_path)["inputs"]
    assert inputs["mask_regions"].endswith("regions.bed")
    assert inputs["summary"] == {"k2": targets["em"][0].outputs["summary"]}
    assert inputs["dating"]["k2"] == {"1date": targets["dating"][0].outputs["table"]}
    assert inputs["cross_validation"] == targets["cv_summary"][0].outputs["table"]
    inputs = summary_params(tmp_path, "sampled")["inputs"]
    assert inputs["mask_regions"] is None and inputs["cross_validation"] is None
    assert not build(tmp_path, {**example_section(), "notebooks": False})[1]["notebooks"]


# A module whose targets follow from a table, and a project step that makes
# the table: what Module.table is for.
TABLE_MODULE = """
import importlib.util
from pathlib import Path

from gwf import AnonymousTarget

HERE = Path(__file__).parent.resolve()
spec = importlib.util.spec_from_file_location("_gm_of_" + HERE.name, {helpers!r})
gm = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gm)


def build(gwf, config, *, prefix, output_dir, run_prefix=None):
    m = gm.Module(HERE, gwf, config, {{"type": "object"}}, prefix=prefix,
                  output_dir=output_dir, run_prefix="")

    def target(step, name, inputs, output):
        return gwf.target_from_template(m.target_name(step, name), AnonymousTarget(
            inputs=inputs, outputs={{"out": m.path(output)}}, options={{}}, spec="",
            working_dir=m.workdir))

    if "record" in m.config:
        return {{"table": [target("table", "all", [m.config["record"]], "table.txt")]}}
    targets = {{}}
    for a in m.config["analyses"]:
        rows = m.table(a["table"], read=lambda p: Path(p).read_text().split(),
                       analysis=a["name"])
        for row in rows or []:
            targets.setdefault("row", []).append(
                target("row", f"{{a['name']}}_{{row}}", [a["table"]], f"{{a['name']}}/{{row}}"))
    return targets
"""


@pytest.fixture
def tables(tmp_path):
    """Defines a workflow of such modules; returns ({module: targets}, warnings)."""
    for name in ("maker", "user"):
        (tmp_path / name).mkdir()
        (tmp_path / name / f"{name}_workflow.py").write_text(
            TABLE_MODULE.format(helpers=str(ROOT / "_gwfmodule.py")))
    (tmp_path / "record.txt").write_text("")

    def define(**modules):
        config = {"modules": {"maker": {"path": "maker", "record": "record.txt"}, **modules}}
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            _, targets = gm.workflow_from_yaml(tmp_path / "analyses.yml")
        return targets, [str(w.message) for w in caught if "waits" in str(w.message)]

    return define


def _write(path, text, mtime):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    os.utime(path, (mtime, mtime))


MADE = "steps/maker/table.txt"
USER = {"path": "user", "analyses": [{"name": "a", "table": MADE}]}


def test_table_is_waited_for_until_it_is_made(tables, tmp_path):
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "table" in targets["maker"]
    assert len(waits) == 1
    assert "user: analysis a waits" in waits[0]
    assert f"{MADE} does not exist yet: maker_table_all makes it" in waits[0]

    _write(tmp_path / "record.txt", "", 1000)
    _write(tmp_path / MADE, "x y", 1000)
    targets, waits = tables(user=USER)
    assert [t.name for t in targets["user"]["row"]] == ["user_row_a_x", "user_row_a_y"]
    assert not waits


def test_outdated_table_is_waited_for(tables, tmp_path):
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "record.txt", "", 1001)
    targets, waits = tables(user=USER)
    assert targets["user"] == {} and "out of date" in waits[0]


def test_table_made_from_an_outdated_table_is_waited_for(tables, tmp_path):
    second = {"path": "maker", "record": MADE}
    user = {"path": "user", "analyses": [{"name": "a", "table": "steps/second/table.txt"}]}
    _write(tmp_path / MADE, "x", 1000)
    _write(tmp_path / "steps/second/table.txt", "x", 1002)
    _write(tmp_path / "record.txt", "", 1001)
    assert tables(second=second, user=user)[0]["user"] == {}
    _write(tmp_path / "record.txt", "", 999)
    assert "row" in tables(second=second, user=user)[0]["user"]


def test_table_that_nothing_makes_is_read_or_an_error(tables, tmp_path):
    user = {"path": "user", "analyses": [{"name": "a", "table": "mine.txt"}]}
    # a ValueError: the module raises the ConfigError of its own copy
    with pytest.raises(ValueError, match="user: analysis a: mine.txt does not exist"):
        tables(user=user)
    _write(tmp_path / "mine.txt", "x", 1000)
    targets, waits = tables(user=user)
    assert len(targets["user"]["row"]) == 1 and not waits


def test_references_to_waiting_targets_wait(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "a", "table": MADE},
                                         {"name": "b", "table": "mine.txt"}]}
    _write(tmp_path / "steps/user/b/x", "z", 1000)
    later = {"path": "user", "analyses": [
        {"name": "of_a", "table": "@user:row/a_x:out"},
        {"name": "of_b", "table": "@user:row/b_x:out"}]}
    every = {"path": "maker", "record": "@user:row:out"}  # of a and b: incomplete
    last = {"path": "user", "analyses": [{"name": "c", "table": "@later:row/of_a_z:out"}]}
    targets, waits = tables(user=user, later=later, every=every, last=last)
    assert [t.name for t in targets["later"]["row"]] == ["later_row_of_b_z"]
    assert targets["every"] == {} and targets["last"] == {}
    assert len(waits) == 4 and all("maker_table_all makes it" in w for w in waits)


def test_wrong_reference_is_an_error_when_nothing_waits(tables, tmp_path):
    _write(tmp_path / "mine.txt", "x", 1000)
    user = {"path": "user", "analyses": [{"name": "b", "table": "mine.txt"}]}
    later = {"path": "user", "analyses": [{"name": "c", "table": "@user:row/nope:out"}]}
    with pytest.raises(gm.ConfigError, match="no target user_row_nope"):
        tables(user=user, later=later)


# -- notebooks -----------------------------------------------------------

def _notebook(path, *sources, outputs=(), text="Title"):
    path.parent.mkdir(parents=True, exist_ok=True)
    cells = [{"cell_type": "markdown", "id": "t", "metadata": {}, "source": [text]}]
    cells += [{"cell_type": "code", "id": f"c{i}", "metadata": {}, "source": [s],
               "execution_count": None, "outputs": list(outputs)}
              for i, s in enumerate(sources)]
    path.write_text(json.dumps({"cells": cells, "metadata": {}, "nbformat": 4,
                                "nbformat_minor": 5}))


STREAM = {"output_type": "stream", "name": "stdout", "text": ["1"]}


def test_every_standard_notebook_must_be_named(tmp_path):
    module = tmp_path / "module"
    (module / "tools").mkdir(parents=True)
    (module / "tools/run_notebook.py").write_text("")
    for name in ("nb02_b", "nb01_a", "scratch"):
        _notebook(module / f"notebooks/{name}.ipynb", "1")
    gwf = Workflow(working_dir=str(tmp_path))
    with _nowarn():
        m = gm.Module(module, gwf, {"rate": 1}, {"type": "object"}, prefix="x",
                      output_dir="steps/x")
        with pytest.raises(gm.ConfigError, match="nb02_b"):
            m.notebooks({"name": "a"}, {"nb01_a.ipynb": {}})
        first, second = m.notebooks({"name": "a"}, {
            "nb02_b.ipynb": {}, "nb01_a.ipynb": {"t": ["one", "two"], "none": None}})
    assert first.name == "x_notebooks_a_nb01_a"
    assert first.inputs["files"] == ["one", "two"] and first.inputs["earlier"] == []
    assert second.inputs["earlier"] == [first.outputs["notebook"]]
    params = json.loads((tmp_path / "steps/x/notebooks/a/nb01_a.json").read_text())
    assert params["config"] == {"rate": 1, "name": "a"}


def test_notebook_names(tmp_path):
    for name in ("nb10_c", "nb02_b", "example"):
        _notebook(tmp_path / f"{name}.ipynb")
    assert gm.find_notebooks(tmp_path) == ["nb02_b.ipynb", "nb10_c.ipynb"]
    _notebook(tmp_path / "nb3_x.ipynb")
    with pytest.raises(gm.ConfigError, match="nb3_x"):
        gm.find_notebooks(tmp_path)


def test_notebook_hash_is_of_the_code(tmp_path):
    runner = _load(ROOT / "tools/run_notebook.py", "_test_runner")
    a, b = tmp_path / "a.ipynb", tmp_path / "b.ipynb"
    _notebook(a, "x = 'æ'")
    _notebook(b, "x = 'æ'", outputs=[STREAM], text="Other text")
    assert gm.notebook_hash(a) == gm.notebook_hash(b) == runner.code_hash(runner.read(a))
    _notebook(b, "x = 2")
    assert gm.notebook_hash(a) != gm.notebook_hash(b)


def _git(folder, *args):
    subprocess.run(["git", "-c", "user.name=t", "-c", "user.email=t@example.com",
                    "-C", str(folder), *args], check=True, capture_output=True)


def test_new_outputs_of_a_notebook_are_not_changes(tmp_path):
    nb = tmp_path / "notebooks/nb01_a.ipynb"
    _notebook(nb, "print(1)")
    _git(tmp_path, "init", "-q")
    _git(tmp_path, "add", "-A")
    _git(tmp_path, "commit", "-qm", "x")
    _notebook(nb, "print(1)", outputs=[STREAM])
    assert not gm.git_state(tmp_path)["dirty"]
    _git(tmp_path, "add", "-A")
    assert not gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(1)", outputs=[STREAM], text="Other text")
    assert gm.git_state(tmp_path)["dirty"]
    _notebook(nb, "print(2)")
    assert gm.git_state(tmp_path)["dirty"]


@pytest.fixture
def project(tmp_path):
    """Defines a project that uses this module and has its own notebooks."""
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")

    def define(entries, names=("nb01_a", "nb02_b"), **section):
        for name in names:
            _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
        config = {"modules": {"mod": {"path": str(ROOT), **example_section(), **section}}}
        if entries is not None:
            config["notebooks"] = entries
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    return define


def test_project_notebooks_run_in_place_in_order(project, tmp_path):
    entries = {"nb02_b.ipynb": {"inputs": {"s": "@mod:notebooks:notebook"}},
               "nb01_a.ipynb": {"inputs": {}}}
    targets = project(entries)
    first, second = targets["notebooks_nb01_a"], targets["notebooks_nb02_b"]
    assert second.inputs["earlier"] == [first.outputs["done"]]
    standard = gm.find_notebooks(ROOT / "notebooks")
    assert len(second.inputs["files"]) == len(example_section()["analyses"]) * len(standard)
    assert "--in-place" in first.spec and str(tmp_path) not in first.spec
    # the notebook changes when it runs, so gwf must not follow the file
    assert not any(p.endswith("nb01_a.ipynb") for p in
                   first.flattened_inputs() + first.flattened_outputs())
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1", outputs=[STREAM])
    assert project(entries, names=())["notebooks_nb01_a"].spec == first.spec
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "2")
    assert project(entries, names=())["notebooks_nb01_a"].spec != first.spec


def test_a_shared_sample_table_goes_to_all_notebooks(tmp_path):
    def define(**config):
        (tmp_path / "analyses.yml").write_text(yaml.safe_dump(
            {"modules": {"mod": {"path": str(ROOT), **example_section()}}, **config}))
        with _nowarn():
            return gm.workflow_from_yaml(tmp_path / "analyses.yml")[0].targets

    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    _notebook(tmp_path / "notebooks/nb01_a.ipynb", "1")
    entries = {"notebooks": {"nb01_a.ipynb": {}}}
    without = define(**entries)
    targets = define(**entries, sample_table={"path": "samples.tsv", "columns": {"sample": "ID"}})
    changed = {n for n in targets if targets[n].spec != without[n].spec}
    assert changed == {n for n in targets if "notebooks_" in n}  # the analyses do not rerun
    assert all("samples.tsv" in targets[n].inputs["files"] for n in changed)
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["inputs"] == {"sample_table": "samples.tsv"}
    assert params["sample_columns"] == {"sample": "ID"}
    define(**entries, sample_table="samples.tsv")
    params = json.loads((tmp_path / "steps/notebooks/nb01_a.json").read_text())
    assert params["sample_columns"] == {}
    with pytest.raises(gm.ConfigError, match="sample_table"):
        define(**entries, sample_table={"columns": {}})


@pytest.mark.parametrize("entries, message", [
    (None, "nb01_a.ipynb, nb02_b.ipynb"),
    ({"nb01_a.ipynb": {}}, "nb02_b.ipynb read"),
    ({"nb01_a.ipynb": {}, "nb02_b.ipynb": {}, "nb03_c.ipynb": {}}, "nb03_c"),
    ({"nb01_a.ipynb": {"like": "mod/nope/nb01_x"}, "nb02_b.ipynb": {}}, "no such standard"),
])
def test_wrong_project_notebooks_are_errors(project, entries, message):
    with pytest.raises(gm.ConfigError, match=message):
        project(entries)


@pytest.mark.filterwarnings("ignore")
def test_project_notebooks_wait_with_their_inputs(tables, tmp_path):
    (tmp_path / "tools").mkdir()
    (tmp_path / "tools/run_notebook.py").write_text("")
    tables(user=USER)  # writes analyses.yml
    for name in ("nb01_a", "nb02_b", "nb03_c"):
        _notebook(tmp_path / f"notebooks/{name}.ipynb", "1")
    config = yaml.safe_load((tmp_path / "analyses.yml").read_text())
    config["notebooks"] = {"nb01_a.ipynb": {}, "nb03_c.ipynb": {},
                           "nb02_b.ipynb": {"inputs": {"rows": "@user:row:out"}}}
    (tmp_path / "analyses.yml").write_text(yaml.safe_dump(config, sort_keys=False))
    with pytest.warns(UserWarning, match="nb02_b .and the later ones. waits"):
        gwf, _ = gm.workflow_from_yaml(tmp_path / "analyses.yml")
    assert [n for n in gwf.targets if n.startswith("notebooks_")] == ["notebooks_nb01_a"]


# -- tools/gwf2dot.py ------------------------------------------------------

def _arrows(text):
    return {tuple(line.strip(" ;").replace('"', "").split(" -> "))
            for line in text.splitlines() if " -> " in line}


def _drawn(needs, modules, **kwargs):
    class Target:
        spec = ""

        def __init__(self, name):
            self.name = name
    modules = {m: {s: [Target(n) for n in names] for s, names in steps.items()}
               for m, steps in modules.items()}
    return _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot").dot(needs, modules, **kwargs)


def test_graph_of_steps():
    needs = {"a1": set(), "a2": set(), "b1": {"a1"}, "b2": {"a2"}, "c": {"a1", "b1", "b2"},
             "notebooks_nb01_x": {"c"}}
    modules = {"one": {"a": ["a1", "a2"], "b": ["b1", "b2"]}, "two": {"c": ["c"]}}
    text = _drawn(needs, modules)
    assert '"one/a" [label="a (2)"];' in text and '"two/c" [label="c"];' in text
    assert 'subgraph "cluster_one"' in text and 'subgraph "cluster_notebooks"' in text
    # a -> c is left out: a -> b -> c says the same
    assert _arrows(text) == {("one/a", "one/b"), ("one/b", "two/c"),
                             ("two/c", "notebooks/nb01_x")}
    each = _drawn(needs, modules, per_target=True)
    assert ("one/a1", "one/b1") in _arrows(each) and ("one/a1", "two/c") not in _arrows(each)


def test_graph_of_steps_that_take_turns():
    needs = {"in": set(), "x1": {"in"}, "y1": {"x1", "in"}, "x2": {"y1", "in"},
             "y2": {"x2", "in"}, "end": {"y2"}}
    text = _drawn(needs, {"m": {"in": ["in"], "x": ["x1", "x2"], "y": ["y1", "y2"],
                                "end": ["end"]}})
    assert "subgraph" not in text  # one module needs no frame
    assert _arrows(text) == {("m/in", "m/x"), ("m/x", "m/y"), ("m/y", "m/x"), ("m/y", "m/end")}


def test_graph_of_nothing_and_of_a_long_chain():
    assert "no analyses yet" in _drawn({}, {})
    chain = {str(i): {str(i - 1)} if i else set() for i in range(5000)}
    assert _arrows(_drawn(chain, {"m": {"s": list(chain)}})) == set()


def test_graph_figure_is_as_high_as_its_levels():
    draw = _load(ROOT / "tools/gwf2dot.py", "_test_gwf2dot")

    def height(needs):
        page = draw.figure(_drawn(needs, {"m": {n: [n] for n in needs}}))
        assert page.startswith("```{dot}\n") and page.endswith("}\n```\n")
        return float(page.split("fig-height: ")[1].split("\n")[0])
    chain = {"a": set(), "b": {"a"}, "c": {"b"}}
    assert height({}) == height({"a": set()}) == 0.5
    assert height(chain) == height({**chain, "d": {"a"}}) == 2.2
    rounds = {"x1": set(), "y1": {"x1"}, "x2": {"y1"}, "y2": {"x2"}}
    text = _drawn(rounds, {"m": {"x": ["x1", "x2"], "y": ["y1", "y2"]}})
    assert "fig-height: 1.35" in draw.figure(text)  # two levels, although in a circle
