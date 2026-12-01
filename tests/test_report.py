"""The HTML report: links, ranks, score tables, the reproducibility check."""


def test_best_value_leaves_out_failed_runs():
    from layout_benchmark.report import _best

    rows = [
        {"layout": "a", "seconds": "0.05", "error": "not set up"},
        {"layout": "b", "seconds": "2"},
        {"layout": "reference", "seconds": "0"},
    ]
    assert _best(rows, "seconds", "lower") == 2


def test_report_links_from_the_manifest(tmp_path):
    from layout_benchmark.report import model_links

    row = {"links": '{"page": "https://example.org/p/"}', "source": str(tmp_path / "m.xml")}
    assert model_links(row) == {"page": "https://example.org/p/", "local file": (tmp_path / "m.xml").as_uri()}
    assert model_links(row, local=False) == {"page": "https://example.org/p/"}


def test_ranks_share_ties_and_skip_missing_values():
    from layout_benchmark.report import ranks

    rows = [
        {"model": "m", "layout": "a", "crossings": "0", "species_drawn": "1"},
        {"model": "m", "layout": "b", "crossings": "0", "species_drawn": "0.5"},
        {"model": "m", "layout": "c", "crossings": "4", "species_drawn": ""},
        {"model": "m", "layout": "d", "crossings": "9", "error": "timeout"},  # failed: not ranked
        {"model": "m", "layout": "reference", "crossings": "0"},  # the reference: not ranked
    ]
    r = ranks(rows)
    assert r[("m", "crossings")] == {"a": 1.5, "b": 1.5, "c": 3}  # lower is better; a tie shares 1 and 2
    assert r[("m", "species_drawn")] == {"a": 1, "b": 2}  # higher is better; no value: not ranked


def test_report_has_score_tables_and_a_summary(tmp_path):
    from layout_benchmark.report import write_report

    rows = [
        {"model": "m", "layout": "graphviz-dot", "seconds": "1", "crossings": "3", "edge_orthogonality": "0.9"},
        {"model": "m", "layout": "igraph-fr", "seconds": "2", "crossings": "1", "edge_orthogonality": "0.5"},
    ]
    for r in rows:
        r.update(species="2", reactions="1", edges="2")
    index = write_report(tmp_path, rows).read_text()
    assert "<table class=sortable>" in index and "summary.html" in index
    assert '<td data-v="1.0" class="c-gd first best">1</td>' in index  # igraph-fr's crossings: the fewest
    assert '<td data-v="0.9" class="c-gd best">0.9</td>' in index  # graphviz-dot's orthogonality: the highest
    summary = (tmp_path / "summary.html").read_text()
    assert "median rank" in summary and "igraph-fr" in summary
    # where each metric comes from, in the headers; what each measures and how, on the summary page
    assert (
        "general graph drawing (gdMetriX)" in index
        and "pathway maps (project 22&#x27;s layout rules and this benchmark&#x27;s checks)" in summary
    )
    assert "<h2 id=metrics>The metrics</h2>" in summary and "number_of_crossings on the drawn edge pieces" in summary


def test_report_shows_the_reproducibility_check_where_it_was_run(tmp_path):
    import csv

    from layout_benchmark.report import write_report
    from layout_benchmark.reproducibility import COLUMNS

    rows = [
        {"model": "m", "layout": "graphviz-dot", "seconds": "1", "crossings": "3"},
        {"model": "m", "layout": "igraph-fr", "seconds": "2", "crossings": "1"},
    ]
    for r in rows:
        r.update(species="2", reactions="1", edges="2")
    index = write_report(tmp_path, rows).read_text()
    assert "reproducible" not in index  # no check run: no column
    with (tmp_path / "reproducibility.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS)
        w.writeheader()
        w.writerow(dict.fromkeys(COLUMNS, "") | {"model": "m", "layout": "graphviz-dot", "verdict": "exact"})
        w.writerow(
            dict.fromkeys(COLUMNS, "")
            | {"model": "m", "layout": "igraph-fr", "verdict": "congruent", "mirrored": "True", "max_shift": "0.4"}
        )
    index = write_report(tmp_path, rows).read_text()
    # after the scorer's score (first in the pathway band), which counts the check as its "reproducible" rule
    assert '<td data-v="exact" class="c-pw yes"' in index
    assert '<td data-v="mirrored" class="c-pw no"' in index
    assert '<td data-v="100" class="c-pw first best" title="reproducible 100' in index
    summary = (tmp_path / "summary.html").read_text()
    assert ">1 / 1</td>" in summary and ">0 / 1</td>" in summary
