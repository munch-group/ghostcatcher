"""
Tests for the module's configuration and targets, and for _gwfmodule.

They build the workflow in a temporary folder (nothing runs). Run them with
`pixi run test`. Keep the tests of _gwfmodule as they are (they belong to the
template) and change the rest to fit your analysis.
"""

import contextlib
import gzip
import importlib.util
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
FILE_KEYS = ("trees", "genetic_map", "poplabels", "mask_regions")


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
        "trees": str(EXAMPLE / "{chrom}.trees"),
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
    assert set(targets) == set(ENTRY.STEPS)
    assert set(gwf.targets) == {
        "mod_install", "mod_labels_example", "mod_mask_example",
        "mod_map_example_chr1", "mod_map_example_chr2",
        "mod_stats_example_chr1", "mod_stats_example_chr2",
        "mod_em_example_k2", "mod_dating_example_k2_1date"}
    for target in gwf.targets.values():
        for path in target.flattened_outputs():
            assert (tmp_path / path).resolve().is_relative_to((tmp_path / "steps/mod").resolve())


def test_specs_run_in_tool_env_and_are_stamped(tmp_path):
    gwf, targets = build(tmp_path)
    for target in gwf.targets.values():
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
    ({"chromosomes": ["chr1", "chr2"], "trees": "one.trees"}, "trees needs {chrom}"),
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
