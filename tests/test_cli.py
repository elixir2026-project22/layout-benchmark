from click.testing import CliRunner

from layout_benchmark.__main__ import main
from layout_benchmark.layouts import LAYOUTS


def test_cli_lists_layouts():
    result = CliRunner().invoke(main, ["layouts"])
    assert result.exit_code == 0
    names = [line.split("\t")[0] for line in result.output.splitlines()]
    assert sorted(names) == sorted(LAYOUTS)


def test_cli_run(tmp_path, tiny_sbml):
    result = CliRunner().invoke(
        main, ["run", str(tiny_sbml), "-l", "graphviz-neato,networkx-spring", "-o", str(tmp_path)]
    )
    assert result.exit_code == 0, result.output
    assert (tmp_path / "results.csv").exists()
    assert (tmp_path / "tiny" / "graphviz-neato.svg").exists()


def test_cli_run_rejects_unknown_layouts(tmp_path, tiny_sbml):
    result = CliRunner().invoke(
        main, ["run", str(tiny_sbml), "-l", "graphviz-neato,no-such-layout", "-o", str(tmp_path)]
    )
    assert result.exit_code != 0 and "unknown layouts: no-such-layout" in result.output
    assert not (tmp_path / "results.csv").exists()


def test_every_layout_spec_is_complete():
    from layout_benchmark.layouts import REGISTRY

    for spec in REGISTRY:
        assert spec.group and spec.link.startswith("https://"), spec.name
        assert spec.sizes in ("given", "escher", None), spec.name


def _run(tmp_path, tiny_sbml):
    out = tmp_path / "out"
    result = CliRunner().invoke(main, ["run", str(tiny_sbml), "-l", "graphviz-neato,networkx-spring", "-o", str(out)])
    assert result.exit_code == 0, result.output
    return out


def test_cli_render_redraws_the_pictures_from_the_saved_drawings(tmp_path, tiny_sbml):
    out = _run(tmp_path, tiny_sbml)
    svg = out / "tiny" / "graphviz-neato.svg"
    svg.unlink()
    (out / "index.html").unlink()
    result = CliRunner().invoke(main, ["render", str(out)])
    assert result.exit_code == 0, result.output
    assert "<svg" in svg.read_text()
    assert (out / "index.html").exists()


def test_cli_report_writes_the_report_from_results_csv(tmp_path, tiny_sbml):
    out = _run(tmp_path, tiny_sbml)
    (out / "index.html").unlink()
    result = CliRunner().invoke(main, ["report", str(out)])
    assert result.exit_code == 0, result.output
    page = (out / "index.html").read_text()
    assert "graphviz-neato" in page and "networkx-spring" in page


def test_cli_publish_copies_the_run_without_local_paths(tmp_path, tiny_sbml):
    out = _run(tmp_path, tiny_sbml)
    site = tmp_path / "site"
    result = CliRunner().invoke(main, ["publish", str(out), str(site), "--name", "run1"])
    assert result.exit_code == 0, result.output
    assert (site / "run1" / "index.html").exists() and (site / "run1" / "tiny" / "graphviz-neato.svg").exists()
    assert '<a href="run1/index.html">run1</a>' in (site / "index.html").read_text()
    header = (site / "run1" / "results.csv").read_text().splitlines()[0].split(",")
    assert "source" not in header and "reference_file" not in header
    local = [str(tmp_path), tmp_path.as_posix()]
    for f in site.rglob("*"):
        if f.is_file():
            text = f.read_text(errors="replace")
            assert not any(p in text for p in local), f
