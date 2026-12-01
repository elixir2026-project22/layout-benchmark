"""Runs, results.csv and the manifest: a crashed layout, the table written whole, score with a manifest, globs."""

import os
import time

import pytest
from click.testing import CliRunner

from layout_benchmark.__main__ import main
from layout_benchmark.graph import read_sbml
from layout_benchmark.runner import read_results, run_layout, write_results

from .conftest import _escher_map


def test_a_crashed_layout_is_reported_at_once_not_as_a_timeout(monkeypatch, tiny_sbml):
    """Issue #33: a worker that dies (a crash in C code, killed for memory) is reported as such, without waiting for
    the timeout."""
    from layout_benchmark import layouts

    monkeypatch.setitem(layouts.LAYOUTS, "crashes", lambda pathway, seed: os._exit(3))
    start = time.perf_counter()
    drawing, seconds, error = run_layout("crashes", read_sbml(tiny_sbml), timeout=60)
    assert drawing is None and error == "worker died (exit code 3)"
    assert time.perf_counter() - start < 20 and seconds < 20


def test_a_layout_still_times_out(monkeypatch, tiny_sbml):
    from layout_benchmark import layouts

    monkeypatch.setitem(layouts.LAYOUTS, "sleeps", lambda pathway, seed: time.sleep(30))
    drawing, seconds, error = run_layout("sleeps", read_sbml(tiny_sbml), timeout=1)
    assert drawing is None and error == "timeout after 1 s" and seconds == 1


def test_results_are_written_whole(tmp_path):
    """Issue #35: the table goes to a temporary file first, then takes the old one's place."""
    rows = [{"model": "m", "layout": "a", "x": "1"}, {"model": "m", "layout": "b", "y": "2"}]
    write_results(tmp_path, rows)
    assert read_results(tmp_path) == [
        {"model": "m", "layout": "a", "x": "1", "y": ""},
        {"model": "m", "layout": "b", "x": "", "y": "2"},
    ]
    assert sorted(p.name for p in tmp_path.iterdir()) == ["results.csv"]
    assert read_results(tmp_path / "nothing") == []


def test_publish_without_results_leaves_the_site_alone(tmp_path):
    """Issue #35: an empty table is refused before the site's copy of the run is removed."""
    out, site = tmp_path / "run", tmp_path / "site"
    out.mkdir()
    write_results(out, [])
    (site / "run").mkdir(parents=True)
    (site / "run" / "index.html").write_text("published")
    result = CliRunner().invoke(main, ["publish", str(out), str(site)])
    assert result.exit_code != 0 and "nothing to publish" in result.output
    assert (site / "run" / "index.html").read_text() == "published"


def test_score_with_a_manifest_keeps_its_credits(tmp_path, tiny_sbml):
    """Issue #34: `score --manifest` writes the rows with the manifest's credits, sets and links, not the old rows."""
    out = tmp_path / "out"
    result = CliRunner().invoke(main, ["run", str(tiny_sbml), "-l", "graphviz-dot", "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert {r.get("credit", "") for r in read_results(out)} == {""}
    (tmp_path / "benchmark.yaml").write_text(
        f"sets:\n  - name: Set A\n    credit: Map, CC BY 4.0\n    models:\n      - name: tiny\n        url: {tiny_sbml}\n"
    )
    result = CliRunner().invoke(main, ["score", str(out), "--manifest", str(tmp_path / "benchmark.yaml")])
    assert result.exit_code == 0, result.output
    rows = read_results(out)
    assert {(r["credit"], r["set"]) for r in rows} == {("Map, CC BY 4.0", "Set A")}
    assert any(r.get("crossings") not in (None, "") for r in rows if r["layout"] == "graphviz-dot")


@pytest.mark.parametrize(
    ("pattern", "matching", "not_matching"),
    [
        ("maps/*.xml", ["maps/a.xml"], ["maps/sub/a.xml", "a.xml"]),
        ("**/*.xml", ["a.xml", "x/y/a.xml"], ["a.sbgn"]),
        ("maps/F00[1-3]-*.xml", ["maps/F001-a.xml", "maps/F003-b.xml"], ["maps/F004-a.xml"]),
        ("maps/F00[!1]-*.xml", ["maps/F002-a.xml"], ["maps/F001-a.xml"]),
        ("maps/a?.xml", ["maps/ab.xml"], ["maps/a.xml", "maps/a/.xml"]),
        ("maps/a+b.xml", ["maps/a+b.xml"], ["maps/aab.xml"]),
    ],
)
def test_manifest_globs(pattern, matching, not_matching):
    """Issue #36: `[...]` classes match (they used to stay literal); `*` and `?` stay in one folder."""
    from layout_benchmark.manifest import _match

    assert all(_match(p, pattern) for p in matching)
    assert not any(_match(p, pattern) for p in not_matching)


def test_append_replaces_only_given_layouts(tmp_path, tiny_sbml):
    import csv

    from layout_benchmark.runner import run

    out = tmp_path / "out"
    run([tiny_sbml], ["graphviz-dot", "graphviz-neato"], out)
    first = {r["layout"]: r for r in csv.DictReader((out / "results.csv").open())}
    run([tiny_sbml], ["graphviz-neato"], out, append=True)
    rows = list(csv.DictReader((out / "results.csv").open()))
    assert sorted(r["layout"] for r in rows) == ["graphviz-dot", "graphviz-neato"]
    assert next(r for r in rows if r["layout"] == "graphviz-dot")["seconds"] == first["graphviz-dot"]["seconds"]


def test_append_of_some_layouts_keeps_the_reference_and_its_scores(tmp_path):
    """`run --append --layouts X` keeps each model's reference row (with its metrics); "reference" among the
    layouts redoes it."""
    import csv
    import json

    from layout_benchmark.datasets import escher_to_sbml
    from layout_benchmark.runner import REFERENCE, run

    sbml, reference = escher_to_sbml(_escher_map(), "Test map")
    (tmp_path / "m.xml").write_text(sbml)
    (tmp_path / "m.escher.json").write_text(json.dumps(reference))
    out = tmp_path / "out"

    def reference_row():
        return next(r for r in csv.DictReader((out / "results.csv").open()) if r["layout"] == REFERENCE)

    run([tmp_path / "m.xml"], ["graphviz-dot"], out, metrics=True)
    assert reference_row()["species_drawn"] != ""
    run([tmp_path / "m.xml"], ["graphviz-neato"], out, append=True)
    assert reference_row()["species_drawn"] != ""
    layouts = sorted(r["layout"] for r in csv.DictReader((out / "results.csv").open()))
    assert layouts == ["graphviz-dot", "graphviz-neato", REFERENCE]
    run([tmp_path / "m.xml"], [REFERENCE], out, append=True)  # redone, without metrics this time
    assert reference_row().get("species_drawn", "") == ""


def test_a_second_command_on_the_same_folder_stops(tmp_path):
    import click
    import pytest

    from layout_benchmark.__main__ import locked

    in_use = pytest.raises(click.ClickException, match="in use by another layout-benchmark command")
    with locked(tmp_path), in_use, locked(tmp_path):
        pass
    with locked(tmp_path):  # free again
        pass


def test_score_drawings_times_out_and_runs_in_parallel(tiny_sbml, monkeypatch):
    """A drawing whose metrics run past the timeout gets an error, the others their metrics; jobs run at once."""
    import time

    from layout_benchmark import runner
    from layout_benchmark.graph import read_sbml

    def metrics(drawing, pathway, reference, layout):
        if layout == "slow":
            time.sleep(60)
        if layout == "broken":
            raise ValueError("no\nmetrics here")
        time.sleep(1)
        return {"crossings": 0.0}

    monkeypatch.setattr(runner, "all_metrics", metrics)
    pathway = read_sbml(tiny_sbml)
    tasks = [(name, None, pathway, None, name) for name in ("slow", "a", "b", "broken")]
    start = time.perf_counter()
    results = {key: (values, error) for key, values, error in runner.score_drawings(tasks, timeout=3, jobs=4)}
    assert time.perf_counter() - start < 10
    assert results["a"] == ({"crossings": 0.0}, None) and results["b"] == ({"crossings": 0.0}, None)
    assert results["slow"] == (None, "metrics timeout after 3 s")
    assert results["broken"] == (None, "ValueError: metrics here")


def test_score_writes_the_metrics_of_saved_drawings(tmp_path, tiny_sbml):
    """`score` computes the metrics from the saved drawings, the same as `run --metrics`, and keeps the other
    columns."""
    import csv

    from click.testing import CliRunner

    from layout_benchmark.__main__ import main
    from layout_benchmark.runner import run

    out = tmp_path / "out"
    run([tiny_sbml], ["graphviz-dot", "igraph-fr"], out, metrics=True)
    scored_by_run = {r["layout"]: r for r in csv.DictReader((out / "results.csv").open())}
    run([tiny_sbml], ["graphviz-dot", "igraph-fr"], out)  # without metrics
    result = CliRunner().invoke(main, ["score", str(out)])
    assert result.exit_code == 0, result.output
    rows = {r["layout"]: r for r in csv.DictReader((out / "results.csv").open())}
    for name, row in rows.items():
        assert row["crossings"] == scored_by_run[name]["crossings"] and row["seconds"] != ""
    assert rows["graphviz-dot"]["overlapping_pairs"] != "" and rows["igraph-fr"]["overlapping_pairs"] == ""


def test_runs_record_tool_versions(tmp_path, tiny_sbml):
    """`run` records each layout's versions; the report shows them; `versions` fills rows made without them."""
    import csv

    from click.testing import CliRunner

    from layout_benchmark.__main__ import main
    from layout_benchmark.runner import run

    out = tmp_path / "out"
    run([tiny_sbml], ["graphviz-dot", "networkx-spring"], out)
    rows = {r["layout"]: r for r in csv.DictReader((out / "results.csv").open())}
    assert (
        rows["graphviz-dot"]["tool_version"].startswith("pygraphviz ")
        and "Graphviz " in rows["graphviz-dot"]["tool_version"]
    )
    assert rows["networkx-spring"]["tool_version"].startswith("networkx ")
    assert rows["graphviz-dot"]["tool_version"] in (out / "index.html").read_text()
    assert rows["graphviz-dot"]["tool_version"] in (out / "summary.html").read_text()
    # a run from before versions were recorded
    old = [{k: v for k, v in r.items() if k != "tool_version"} for r in rows.values()]
    with (out / "results.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(old[0]))
        w.writeheader()
        w.writerows(old)
    assert CliRunner().invoke(main, ["versions", str(out)]).exit_code == 0
    again = {r["layout"]: r["tool_version"] for r in csv.DictReader((out / "results.csv").open())}
    assert again == {k: r["tool_version"] for k, r in rows.items()}


def test_tool_version_is_the_tools_own(tmp_path):
    """A tool folder that is no clone of its own (inside another repository) never gets that repository's commit."""
    import subprocess

    from layout_benchmark.versions import _tool_version

    assert _tool_version(tmp_path / "missing", "x") == "not set up"
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    (tmp_path / "tool").mkdir()
    assert _tool_version(tmp_path / "tool", "x") == "unknown"
    clone = tmp_path / "clone"
    subprocess.run(["git", "init", "-q", str(clone)], check=True)
    git = ["git", "-C", str(clone), "-c", "user.name=t", "-c", "user.email=t@t"]
    subprocess.run([*git, "commit", "-q", "--allow-empty", "-m", "x"], check=True)
    subprocess.run([*git, "tag", "v1.2"], check=True)
    assert _tool_version(clone, "x") == "v1.2"


def test_the_site_index_links_the_api_docs_and_does_not_list_them_as_a_run(tmp_path):
    """Issue #39: the API docs live in SITE/api/ (published by the docs workflow); the landing page links them and
    lists only the runs."""
    from layout_benchmark.__main__ import write_site_index

    for folder in ("all", "api"):
        (tmp_path / folder).mkdir()
        (tmp_path / folder / "index.html").write_text("page")
    (tmp_path / "not-a-run").mkdir()
    write_site_index(tmp_path)
    page = (tmp_path / "index.html").read_text()
    assert '<a href="api/index.html">API docs</a>' in page
    assert '<li><a href="all/index.html">all</a></li>' in page
    assert '<li><a href="api/' not in page and "not-a-run" not in page
    assert (tmp_path / ".nojekyll").exists()
