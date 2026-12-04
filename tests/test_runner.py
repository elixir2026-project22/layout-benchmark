"""Runs, results.csv and the manifest: a crashed layout, the table written whole, score with a manifest, globs."""

import os
import time

import pytest
from click.testing import CliRunner

from layout_benchmark.__main__ import main
from layout_benchmark.graph import read_sbml
from layout_benchmark.runner import read_results, run_layout, write_results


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


def _raises(message):
    raise ValueError(message)


def test_run_in_process_returns_the_value_and_reports_errors():
    """Issue #18: any callable runs in its own process with a timeout, as a layout does."""
    from layout_benchmark.runner import run_in_process

    value, seconds, error = run_in_process(lambda x: x + 1, (1,), 10)
    assert (value, error) == (2, None) and seconds < 10
    value, _, error = run_in_process(_raises, ("no",), 10)
    assert value is None and error == "ValueError: no"
    value, seconds, error = run_in_process(time.sleep, (30,), 1)
    assert value is None and error == "timeout after 1 s" and seconds == 1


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
