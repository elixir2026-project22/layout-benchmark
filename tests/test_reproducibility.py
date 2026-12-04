import csv
import math

import pytest
from click.testing import CliRunner

from layout_benchmark.__main__ import main
from layout_benchmark.reproducibility import COLUMNS, check, compare_runs

# a 2 x 1 rectangle with a fifth node off-centre, so that it has no symmetry of its own
SHAPE = {"a": (0.0, 0.0), "b": (2.0, 0.0), "c": (2.0, 1.0), "d": (0.0, 1.0), "e": (0.5, 0.25)}


def _transformed(pos, angle=0.0, scale=1.0, shift=(0.0, 0.0), mirror=False):
    out = {}
    for n, (x, y) in pos.items():
        if mirror:
            x = -x
        xr = x * math.cos(angle) - y * math.sin(angle)
        yr = x * math.sin(angle) + y * math.cos(angle)
        out[n] = (scale * xr + shift[0], scale * yr + shift[1])
    return out


def test_identical_runs_are_exact():
    r = compare_runs(SHAPE, dict(SHAPE))
    assert r["verdict"] == "exact"
    assert r["max_shift"] == 0 and r["median_shift"] == 0
    assert r["procrustes"] == pytest.approx(0, abs=1e-12)
    assert r["mirrored"] is None
    assert r["nodes_compared"] == 5 and r["nodes_in_one_run"] == 0


def test_moved_turned_and_scaled_is_congruent_not_mirrored():
    r = compare_runs(SHAPE, _transformed(SHAPE, angle=0.7, scale=3.0, shift=(10.0, -4.0)))
    assert r["verdict"] == "congruent"
    assert r["mirrored"] is False
    assert r["max_shift"] > 0
    assert r["procrustes"] == pytest.approx(0, abs=1e-9)


def test_mirror_image_is_congruent_and_mirrored():
    # what the comparison with the reference cannot see: the same shape, drawn the other way round
    r = compare_runs(SHAPE, _transformed(SHAPE, angle=0.3, mirror=True))
    assert r["verdict"] == "congruent"
    assert r["mirrored"] is True


def test_one_node_moved_differs_with_a_known_shift():
    second = {**SHAPE, "c": (2.0, 2.0)}  # c moves up by 1; the second drawing is 2 x 2, diagonal sqrt(8)
    r = compare_runs(SHAPE, second)
    assert r["verdict"] == "differs"
    assert r["max_shift"] == pytest.approx(1 / math.sqrt(8))
    assert r["median_shift"] == 0  # the other four nodes stay
    assert r["procrustes"] > 1e-6
    assert r["mirrored"] is None


def test_runs_that_draw_other_nodes_differ():
    second = {**SHAPE, "f": (1.0, 1.0)}
    r = compare_runs(SHAPE, second)
    assert r["verdict"] == "differs"
    assert r["nodes_compared"] == 5 and r["nodes_in_one_run"] == 1


def test_too_small_to_compare():
    assert compare_runs({"a": (0, 0), "b": (1, 1)}, {"a": (0, 0), "b": (1, 1)})["verdict"] == "too_small"
    same_point = dict.fromkeys("abc", (1.0, 1.0))
    assert compare_runs(same_point, same_point)["verdict"] == "too_small"


def test_check_runs_each_layout_twice(tiny_sbml):
    rows = list(check([tiny_sbml], ["graphviz-neato", "networkx-spring"], seed=2, timeout=60))
    assert [r["layout"] for r in rows] == ["graphviz-neato", "networkx-spring"]
    for r in rows:
        assert list(r) == COLUMNS
        assert r["verdict"] == "exact", r
        assert r["model"] == "tiny" and r["seed"] == 2 and r["nodes"] == 7
        assert r["seconds_first"] is not None and r["seconds_second"] is not None


def test_check_reports_a_failing_layout_as_error(tiny_sbml):
    (row,) = check([tiny_sbml], ["no-such-layout"], timeout=60)
    assert row["verdict"] == "error" and row["error"]
    assert row["max_shift"] is None


def test_cli_reproducibility(tmp_path, tiny_sbml):
    out = tmp_path / "repro.csv"
    result = CliRunner().invoke(
        main, ["reproducibility", str(tiny_sbml), "-l", "graphviz-dot,igraph-kk", "-o", str(out)]
    )
    assert result.exit_code == 0, result.output
    with out.open() as f:
        rows = list(csv.DictReader(f))
    assert [(r["layout"], r["verdict"]) for r in rows] == [("graphviz-dot", "exact"), ("igraph-kk", "exact")]
    assert "graphviz-dot\texact 1" in result.output


def test_cli_reproducibility_rejects_an_unknown_layout(tmp_path, tiny_sbml):
    result = CliRunner().invoke(main, ["reproducibility", str(tiny_sbml), "-l", "nope", "-o", str(tmp_path / "r.csv")])
    assert result.exit_code != 0
    assert "unknown layouts: nope" in result.output


def test_check_against_a_saved_run_runs_each_layout_once_more(tmp_path, tiny_sbml):
    from layout_benchmark.runner import run

    out = tmp_path / "run"
    run([tiny_sbml], ["graphviz-neato", "networkx-spring"], out, seed=2, timeout=60)
    rows = list(check([tiny_sbml], ["graphviz-neato", "networkx-spring", "igraph-kk"], seed=2, against=out))
    by = {r["layout"]: r for r in rows}
    assert by["graphviz-neato"]["verdict"] == "exact" and by["networkx-spring"]["verdict"] == "exact"
    assert by["graphviz-neato"]["seconds_first"] is None and by["graphviz-neato"]["seconds_second"] is not None
    # no saved drawing (not in that run): an error, not run again
    assert by["igraph-kk"]["verdict"] == "error" and by["igraph-kk"]["seconds_second"] is None
    # another seed than the saved run's: a different drawing
    (other,) = check([tiny_sbml], ["networkx-spring"], seed=5, against=out)
    assert other["verdict"] == "differs"


# across seeds: each layout once per seed, each drawing compared with the first seed's


def test_across_seeds_a_layout_that_ignores_the_seed_is_exact(tiny_sbml):
    from layout_benchmark.reproducibility import SEED_COLUMNS, across_seeds

    rows = list(across_seeds([tiny_sbml], ["graphviz-dot"], seeds=[0, 1, 2], timeout=60))
    assert [(r["seed"], r["base_seed"]) for r in rows] == [(1, 0), (2, 0)]
    for r in rows:
        assert list(r) == SEED_COLUMNS
        assert r["verdict"] == "exact", r
        assert r["model"] == "tiny" and r["layout"] == "graphviz-dot" and r["nodes"] == 7
        assert r["seconds"] is not None and r["seconds_base"] is not None


def test_across_seeds_a_seeded_layout_draws_another_drawing(tiny_sbml):
    from layout_benchmark.reproducibility import across_seeds

    (row,) = across_seeds([tiny_sbml], ["networkx-spring"], seeds=[2, 5], timeout=60)
    assert (row["seed"], row["base_seed"]) == (5, 2)
    assert row["verdict"] == "differs"
    assert row["procrustes"] > 1e-6


def test_across_seeds_a_failing_layout_is_an_error_per_seed(tiny_sbml):
    from layout_benchmark.reproducibility import across_seeds

    rows = list(across_seeds([tiny_sbml], ["no-such-layout"], seeds=[0, 1, 2], timeout=60))
    assert [r["seed"] for r in rows] == [1, 2]
    assert all(r["verdict"] == "error" and r["error"] for r in rows)


def test_across_seeds_needs_two_distinct_seeds(tiny_sbml):
    from layout_benchmark.reproducibility import across_seeds

    with pytest.raises(ValueError):
        list(across_seeds([tiny_sbml], ["graphviz-dot"], seeds=[3, 3]))


def test_cli_reproducibility_across_seeds(tmp_path, tiny_sbml):
    from layout_benchmark.reproducibility import SEED_COLUMNS

    out = tmp_path / "seeds.csv"
    result = CliRunner().invoke(
        main, ["reproducibility", str(tiny_sbml), "-l", "graphviz-dot", "--seeds", "0,1,2", "-o", str(out)]
    )
    assert result.exit_code == 0, result.output
    with out.open() as f:
        reader = csv.DictReader(f)
        assert reader.fieldnames == SEED_COLUMNS
        rows = list(reader)
    assert [(r["seed"], r["base_seed"], r["verdict"]) for r in rows] == [("1", "0", "exact"), ("2", "0", "exact")]
    assert "graphviz-dot\texact 2" in result.output


def test_cli_reproducibility_seeds_rejects_against_and_a_single_seed(tmp_path, tiny_sbml):
    args = ["reproducibility", str(tiny_sbml), "-l", "graphviz-dot", "-o", str(tmp_path / "s.csv")]
    one = CliRunner().invoke(main, [*args, "--seeds", "4"])
    assert one.exit_code != 0 and "at least two" in one.output
    both = CliRunner().invoke(main, [*args, "--seeds", "0,1", "--against", str(tmp_path)])
    assert both.exit_code != 0 and "--against" in both.output


def test_shifts_match_compare_runs():
    """Issue #18: the shift code is shared by the reproducibility check and the extension check."""
    from layout_benchmark.reproducibility import compare_runs, shifts

    first = {"a": (0.0, 0.0), "b": (3.0, 0.0), "c": (0.0, 4.0)}
    second = {"a": (0.0, 0.0), "b": (3.0, 0.0), "c": (3.0, 4.0), "d": (9.0, 9.0)}
    ids, a, b, shift = shifts(first, second)
    assert ids == ["a", "b", "c"] and a.shape == b.shape == (3, 2)
    assert shift.max() == compare_runs(first, second)["max_shift"]
    assert shifts({"a": (0, 0), "b": (1, 1)}, {"a": (0, 0), "b": (1, 1)})[3] is None  # fewer than 3 shared
