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


def test_cli_extend_writes_its_table(tmp_path):
    from layout_benchmark.extend import COLUMNS

    from .conftest import make_sbml

    chain = make_sbml(tmp_path / "chain.xml", [(f"r{i}", [f"S{i}"], [f"S{i + 1}"], []) for i in range(10)])
    out = tmp_path / "extend.csv"
    args = ["extend", str(chain), "-l", "networkx-spring", "-o", str(out)]
    result = CliRunner().invoke(main, [*args, "--scenarios", "random"])
    assert result.exit_code == 0, result.output
    lines = out.read_text().splitlines()
    assert lines[0].split(",") == COLUMNS and len(lines) == 2
    bad = CliRunner().invoke(main, [*args, "--scenarios", "nope"])
    assert bad.exit_code != 0 and "tail, random" in bad.output
    assert CliRunner().invoke(main, [*args, "--fraction", "1.5"]).exit_code != 0
    empty = CliRunner().invoke(main, [*args, "--modes", ","])
    assert empty.exit_code == 2 and "none given" in empty.output  # a usage error, not a crash


def test_cli_extend_knows_the_four_modes(tmp_path):
    from .conftest import make_sbml

    chain = make_sbml(tmp_path / "chain.xml", [(f"r{i}", [f"S{i}"], [f"S{i + 1}"], []) for i in range(10)])
    args = ["extend", str(chain), "-l", "networkx-spring", "-o", str(tmp_path / "e.csv"), "--scenarios", "random"]
    ok = CliRunner().invoke(main, [*args, "--modes", "warm,pinned"])
    assert ok.exit_code == 0, ok.output
    assert len((tmp_path / "e.csv").read_text().splitlines()) == 2  # header + networkx-spring pinned
    bad = CliRunner().invoke(main, [*args, "--modes", "nope"])
    assert bad.exit_code == 2 and "relayout, native, warm, pinned" in bad.output
