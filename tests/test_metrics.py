"""Metrics on the drawing as shown."""

import pytest

from layout_benchmark.drawing import Drawing
from layout_benchmark.graph import read_sbml
from layout_benchmark.layouts import layout
from layout_benchmark.metrics import (
    all_metrics,
    compartment_metrics,
    general_metrics,
    overlaps,
    own_sizes,
    participant_consistency,
    reference_similarity,
    segment_graph,
)

from .conftest import make_sbml


def test_general_metrics_smoke(tiny_sbml):
    """gdMetriX's metrics are tested upstream; here only that they run on our drawings."""
    p = read_sbml(tiny_sbml)
    m = general_metrics(layout("graphviz-neato", p))
    assert m["crossings"] >= 0
    assert m["aspect_ratio"] > 0


def _line(tmp_path):
    """One reaction S -> r -> P."""
    return read_sbml(make_sbml(tmp_path / "line.xml", [("r", ["S"], ["P"], [])]))


def _drawn(p, pos, routes=None, **sizes):
    d = Drawing.of(p, pos)
    d.routes = routes or {}
    for n, (w, h) in sizes.items():
        d.graph.nodes[n].update(own_shape="box", own_width=w, own_height=h)
    return d


def test_metrics_on_a_drawing_with_clones_and_left_out_nodes(tmp_path):
    """The drawing as shown: a clone is a node with its own edge, a node left out is absent (no error)."""
    p = read_sbml(make_sbml(tmp_path / "two.xml", [("r1", ["A"], ["B"], []), ("r2", ["B"], ["C"], [])]))
    d = Drawing.of(p, {"A": (0, 0), "r1": (100, 0), "B": (200, 0), "r2": (300, 100)})  # C left out
    d.graph.add_node("B@2", **{**d.graph.nodes["B"], "of": "B"})  # B drawn again, next to r2
    d.pos["B@2"] = (300, 0)
    d.graph.remove_edge("B", "r2")
    d.graph.add_edge("B@2", "r2", arc="consumption")
    m = all_metrics(d, p, layout="test")
    assert m["species_drawn"] == pytest.approx(2 / 3) and m["reactions_drawn"] == 1
    assert m["drawn_per_node"] == pytest.approx(5 / 4)
    assert m["crossings"] == 0 and m["overlapping_pairs"] is None  # no node sizes for an unknown layout


def test_crossings_follow_the_routes(tmp_path):
    """Two edges whose straight lines don't cross, but whose drawn routes do; a piece shared by two edges counts
    once (no crossing with itself)."""
    p = read_sbml(make_sbml(tmp_path / "x.xml", [("r1", ["A"], ["B"], []), ("r2", ["C"], ["D"], [])]))
    pos = {"A": (0, 0), "r1": (100, 0), "B": (200, 0), "C": (0, 100), "r2": (100, 100), "D": (200, 100)}
    assert general_metrics(_drawn(p, pos))["crossings"] == 0
    routed = _drawn(p, pos, routes={("A", "r1"): [(50, 150)]})  # A -> up across C-r2 -> back down across it -> r1
    assert general_metrics(routed)["crossings"] == 2
    shared = _drawn(p, pos, routes={("A", "r1"): [(50, 0)], ("r1", "B"): [(150, 0)]})
    g, _ = segment_graph(shared)
    assert g.number_of_edges() == 4 + 2  # A-bend-r1, r1-bend-B, and r2's two straight edges


def test_overlaps_use_the_tools_own_sizes(tmp_path):
    p = _line(tmp_path)
    close = {"S": (0, 0), "r": (500, 0), "P": (30, 0)}
    assert overlaps(_drawn(p, close), None)["overlapping_pairs"] is None  # no sizes: not applicable
    # boxes 60 wide: S and P 30 apart overlap; 60 apart they only touch
    sized = {"S": (60, 20), "r": (10, 10), "P": (60, 20)}
    d = _drawn(p, close, **sized)
    assert overlaps(d, own_sizes(d, p))["overlapping_pairs"] == 1
    d = _drawn(p, dict(close, P=(60, 0)), **sized)
    assert overlaps(d, own_sizes(d, p))["overlapping_pairs"] == 0
    # small own sizes: no overlap at the same positions (our SBGN sizes would overlap)
    d = _drawn(p, close, S=(20, 20), r=(10, 10), P=(20, 20))
    assert overlaps(d, own_sizes(d, p))["overlapping_pairs"] == 0
    # the sizes we give Graphviz and cytoscape.js; Escher's circles for the Escher tools
    assert own_sizes(_drawn(p, close), p, "graphviz-dot")["S"][0] == "box"
    assert own_sizes(_drawn(p, close), p, "sbml2map")["S"] == ("circle", 40.0, 40.0)
    assert own_sizes(_drawn(p, close), p, "igraph-fr") is None


def test_participant_consistency(tmp_path):
    p = _line(tmp_path)
    assert participant_consistency(_drawn(p, {"S": (0, 0), "r": (100, 0), "P": (200, 0)})) == 1.0
    # product on the reactant's side
    assert participant_consistency(_drawn(p, {"S": (0, 0), "r": (100, 0), "P": (10, 50)})) == 0.0
    # ... but its drawn route leaves the reaction on the other side
    routed = _drawn(p, {"S": (0, 0), "r": (100, 0), "P": (10, 50)}, routes={("r", "P"): [(150, 0), (150, 50)]})
    assert participant_consistency(routed) == 1.0


def test_compartment_metrics_use_the_drawn_boxes(tmp_path):
    path = make_sbml(
        tmp_path / "comp.xml",
        [("r1", ["A", "B"], ["C"], []), ("r2", ["X", "Y"], ["Z"], [])],
        compartments=("c1", "c2"),
        species_compartment={"X": "c2", "Y": "c2", "Z": "c2"},
    )
    p = read_sbml(path)
    pos = {"A": (0, 0), "B": (100, 0), "C": (50, 100), "X": (500, 0), "Y": (600, 0), "Z": (550, 100)}
    d = _drawn(p, {**pos, "r1": (50, 50), "r2": (550, 50)})
    assert compartment_metrics(d, p)["species_outside_compartment"] is None  # no boxes drawn
    d.compartments = {"c1": {"box": [-10, -10, 110, 110]}, "c2": {"box": [490, -10, 610, 110]}}
    m = compartment_metrics(d, p)
    assert m["species_outside_compartment"] == 0 and m["compartments_overlapping"] == 0
    d.pos["Z"] = (50, 30)  # Z drawn in c1's box
    assert compartment_metrics(d, p)["species_outside_compartment"] == pytest.approx(1 / 6)
    d.compartments["c2"] = {"box": [20, 20, 40, 40]}  # nested in c1: fine
    assert compartment_metrics(d, p)["compartments_overlapping"] == 0
    d.compartments["c2"] = {"box": [100, 100, 200, 200]}  # half over c1
    assert compartment_metrics(d, p)["compartments_overlapping"] == 1


def test_reference_similarity_survives_a_drawing_on_one_point():
    ref = {"a": (0, 0), "b": (1, 0), "c": (0, 2)}
    m = reference_similarity(dict.fromkeys(ref, (5.0, 5.0)), ref)
    assert m["procrustes"] is None and m["reference_nodes"] == 3


def test_reference_similarity_invariances():
    ref = {"a": (0, 0), "b": (1, 0), "c": (0, 2), "d": (3, 1), "e": (2, 4)}
    # rotated 90°, scaled 5x, mirrored, moved
    moved = {n: (-5 * y + 7, -5 * x - 2) for n, (x, y) in ref.items()}
    m = reference_similarity(moved, ref, k=2)
    assert m["procrustes"] == pytest.approx(0, abs=1e-12)
    assert m["distance_correlation"] == pytest.approx(1)
    assert m["knn_preservation"] == pytest.approx(1)


def test_every_metric_says_where_it_comes_from_and_how():
    from itertools import groupby

    from layout_benchmark.metrics import METRICS, SOURCES

    # the report's header bands and groups are spans: each must be one contiguous run of columns
    bands = [k for k, _ in groupby(SOURCES[m.source][0] for m in METRICS)]
    groups = [k for k, _ in groupby((SOURCES[m.source][0], m.group) for m in METRICS)]
    assert len(bands) == len(set(bands)) and len(groups) == len(set(groups))

    assert len({m.column for m in METRICS}) == len(METRICS)
    for m in METRICS:
        assert m.source in SOURCES and m.description and m.how, m.column
        assert m.better in ("lower", "higher", None), m.column


def test_a_drawing_on_one_line_keeps_its_metrics(tmp_path):
    """Issue #50: gdMetriX's homogeneity divides by the bounding box's height, zero for nodes on one line; it is left
    empty, and the drawing's other metrics stay."""
    from layout_benchmark.metrics import general_metrics

    p = read_sbml(make_sbml(tmp_path / "chain.xml", [("r1", ["A"], ["B"], []), ("r2", ["B"], ["C"], [])]))
    m = general_metrics(Drawing.of(p, {"A": (0, 0), "r1": (50, 0), "B": (100, 0), "r2": (150, 0), "C": (200, 0)}))
    assert m["homogeneity"] is None and "metrics_error" not in m
    assert m["crossings"] == 0 and m["aspect_ratio"] is not None and m["angular_resolution"] is not None


def test_knn_preservation_with_a_kd_tree_equals_the_dense_count():
    """Without ties between distances, the KD-tree finds the same k nearest neighbours as all pairwise distances."""
    import numpy as np

    rng = np.random.default_rng(3)
    a, b = rng.random((60, 2)), rng.random((60, 2))
    names = [f"n{i}" for i in range(60)]
    k = 5

    def dense(xy):
        d = np.linalg.norm(xy[:, None, :] - xy[None, :, :], axis=2)
        np.fill_diagonal(d, np.inf)
        return [set(np.argsort(row)[:k]) for row in d]

    expected = float(np.mean([len(x & y) / k for x, y in zip(dense(a), dense(b))]))
    m = reference_similarity(dict(zip(names, map(tuple, a))), dict(zip(names, map(tuple, b))), k=k)
    assert m["knn_preservation"] == pytest.approx(expected)
