"""The layouts: every node placed, seeds, the external tools' adapters and timeouts."""

import math

import pytest
from scipy.spatial.distance import pdist

from layout_benchmark.drawing import SPACING
from layout_benchmark.graph import read_sbml
from layout_benchmark.layouts import REGISTRY, layout

from .conftest import make_sbml


@pytest.mark.parametrize("name", [s.name for s in REGISTRY if s.tool is None])  # tools: own environments
def test_every_layout_places_every_node(tiny_sbml, name):
    p = read_sbml(tiny_sbml)
    d = layout(name, p, seed=1)
    assert d.placed() == set(p.graph)
    assert all(math.isfinite(c) for xy in d.pos.values() for c in xy)


SEEDED = [s.name for s in REGISTRY if s.tool is None and s.name not in ("graphviz-fdp", "graphviz-sfdp")]


@pytest.mark.parametrize("name", SEEDED)
def test_the_same_seed_gives_the_same_layout(tiny_sbml, name):
    p = read_sbml(tiny_sbml)
    assert layout(name, p, seed=3).pos == layout(name, p, seed=3).pos


def test_tools_run_with_the_hash_seed_fixed(monkeypatch):
    from layout_benchmark.external import _tool_env

    monkeypatch.setenv("SOME_VARIABLE", "kept")
    env = _tool_env(7)
    assert env["PYTHONHASHSEED"] == "7" and env["SOME_VARIABLE"] == "kept"
    assert _tool_env(2**32 + 5)["PYTHONHASHSEED"] == "5"  # Python accepts 0 to 2**32 - 1


def test_layout_is_reproducible_and_scaled_only_for_drawing(tiny_sbml):
    p = read_sbml(tiny_sbml)
    a = layout("networkx-spring", p, seed=3)
    b = layout("networkx-spring", p, seed=3)
    assert a.node_positions() == b.node_positions()
    # the common scale: nearest neighbours SPACING median node widths apart; a uniform scale, shapes unchanged
    import numpy as np
    from scipy.spatial import cKDTree

    scaled = a.normalised()
    xy = np.array(list(scaled.pos.values()))
    nn = cKDTree(xy).query(xy, k=2)[0][:, 1]
    widths = [d["width"] for _, d in scaled.graph.nodes(data=True)]
    assert np.median(nn) == pytest.approx(SPACING * np.median(widths))
    raw = np.array(list(a.pos.values()))
    ratio = pdist(xy) / pdist(raw)
    assert np.allclose(ratio, ratio[0])


def test_graphviz_keeps_its_coordinates(tiny_sbml):
    """A layout is returned in the tool's own coordinates (Graphviz: points), not rescaled."""
    p = read_sbml(tiny_sbml)
    d = layout("graphviz-neato", p)
    xs = [x for x, _ in d.pos.values()]
    assert min(xs) >= 0  # Graphviz's own coordinates start at its margin, not centred on 0


def test_escher_species_on_both_sides_take_their_side_from_the_segments(tmp_path):
    """A -> A (one id on both sides, as when a tool merges species by name): each copy's side comes from its
    segment's direction (metabolite -> midmarker: consumed; midmarker -> metabolite: produced)."""
    from layout_benchmark.external import escher_drawing
    from layout_benchmark.graph import CONSUMPTION, PRODUCTION

    p = read_sbml(make_sbml(tmp_path / "m.xml", [("r1", ["A"], ["B"], [])]))
    nodes = {
        "1": {"node_type": "metabolite", "bigg_id": "A", "x": 0, "y": 200, "node_is_primary": True},
        "2": {"node_type": "midmarker", "x": 0, "y": 100},
        "3": {"node_type": "metabolite", "bigg_id": "A", "x": 0, "y": 0, "node_is_primary": True},
    }
    segments = {"a": {"from_node_id": "1", "to_node_id": "2"}, "b": {"from_node_id": "2", "to_node_id": "3"}}
    reaction = {
        "bigg_id": "r1",
        "metabolites": [{"bigg_id": "A", "coefficient": -1}, {"bigg_id": "A", "coefficient": 1}],
        "segments": segments,
    }
    d = escher_drawing(p, [{}, {"nodes": nodes, "reactions": {"0": reaction}}])
    assert d.graph.edges["A@1", "r1"]["arc"] == CONSUMPTION
    assert d.graph.edges["r1", "A@3"]["arc"] == PRODUCTION


def test_escher_ids_match_sbml_ids():
    import networkx as nx

    from layout_benchmark.external import _id_lookup
    from layout_benchmark.graph import Pathway

    g = nx.DiGraph()
    g.add_nodes_from(["M_glc__45__D_e", "R_EX_glc__45__D_e", "s_n0"])
    lookup = _id_lookup(Pathway(name="t", graph=g))
    assert lookup["glc-D_e"] == lookup["glc__45__D_e"] == lookup["M_glc__45__D_e"] == "M_glc__45__D_e"
    assert lookup["EX_glc-D_e"] == "R_EX_glc__45__D_e" and lookup["s_n0"] == "s_n0"


def test_timeout_kills_the_tools_a_layout_started(tiny_sbml, tmp_path, monkeypatch):
    import subprocess
    import time
    from pathlib import Path

    from layout_benchmark import layouts, runner
    from layout_benchmark.graph import read_sbml

    pid_file = tmp_path / "pid"

    def hangs(pathway, seed):  # an external tool that runs past the timeout
        child = subprocess.Popen(["sleep", "60"])
        pid_file.write_text(str(child.pid))
        child.wait()

    monkeypatch.setitem(layouts.LAYOUTS, "hangs", hangs)
    positions, _, error = runner.run_layout("hangs", read_sbml(tiny_sbml), timeout=1)
    assert positions is None and error.startswith("timeout")
    pid = int(pid_file.read_text())
    for _ in range(50):  # the kill is asynchronous
        if not Path(f"/proc/{pid}").exists() or "Z" in Path(f"/proc/{pid}/stat").read_text().split()[2]:
            break
        time.sleep(0.1)
    else:
        raise AssertionError("the tool's process is still running")


def test_sbmlnetwork_layout_has_only_the_runs_timeout(monkeypatch, tiny_sbml):
    """SBMLNetwork's layout has no timeout of its own (the run's timeout applies, as to every layout); reading an
    SBML Layout keeps one (it runs outside a layout run)."""
    from layout_benchmark import sbmlnet
    from layout_benchmark.graph import read_sbml

    timeouts = []

    def fake_helper(*args, timeout=600):
        timeouts.append((args[0], timeout))
        raise RuntimeError("stop")

    monkeypatch.setattr(sbmlnet, "_helper", fake_helper)
    pathway = read_sbml(tiny_sbml)
    for call in (lambda: sbmlnet.autolayout(pathway, 0), lambda: sbmlnet.read_layout(pathway, tiny_sbml)):
        with pytest.raises(RuntimeError, match="stop"):
            call()
    assert timeouts == [("layout", None), ("read", 600)]


def test_elk_gets_the_runs_seed_as_seed_plus_one(tmp_path):
    """ELK has its own generator (`elk.randomSeed`, 0 = from the system clock): js/layout.mjs passes seed + 1, so one
    seed gives one drawing (also the default seed 0) and another seed another."""
    from layout_benchmark.layouts import JS_DIR

    if not (JS_DIR / "node_modules").exists():
        pytest.skip("js/node_modules not installed")
    p = read_sbml(
        make_sbml(
            tmp_path / "ring.xml",
            [(f"r{i}", [f"S{i}"], [f"S{(i + 1) % 12}"], []) for i in range(12)] + [("x", ["S0"], ["S6"], [])],
        )
    )

    def drawing(seed):
        return {n: tuple(round(c, 6) for c in xy) for n, xy in layout("cytoscape-elk-force", p, seed).pos.items()}

    assert drawing(0) == drawing(0)
    assert drawing(0) != drawing(1)


def test_sbmlnetwork_drawing_is_read_in_its_own_coordinates(tiny_sbml):
    """sbmlnet._to_drawing: y turned up, the tool's boxes kept as its own sizes, arcs from the pathway where it has
    the edge, nodes of other species and empty compartments left out."""
    from layout_benchmark.graph import MODULATION, PRODUCTION
    from layout_benchmark.sbmlnet import _to_drawing

    p = read_sbml(tiny_sbml)
    data = {
        "nodes": [
            {"id": "A", "of": "A", "kind": "species", "x": 10, "y": 20, "w": 40, "h": 20},
            {"id": "A_2", "of": "A", "kind": "species", "x": 90, "y": 20},  # an alias, no size
            {"id": "r1", "of": "r1", "kind": "reaction", "x": 50, "y": 60},
            {"id": "E", "of": "E", "kind": "species", "x": 50, "y": 100},
            {"id": "Z", "of": "not-in-the-model", "kind": "species", "x": 0, "y": 0},
        ],
        "edges": [
            {"source": "A", "target": "r1"},  # in the pathway: its arc
            {"source": "r1", "target": "A_2"},  # not in the pathway, from a reaction: production
            {"source": "E", "target": "A"},  # not in the pathway, from a species: modulation
            {"source": "Z", "target": "r1"},  # Z left out
        ],
        "compartments": [
            {"id": "c", "x": 0, "y": 0, "w": 200, "h": 150},
            {"id": "empty", "x": 0, "y": 0, "w": 0, "h": 0},
        ],
    }
    d = _to_drawing(p, data)
    assert set(d.graph) == {"A", "A_2", "r1", "E"}
    assert d.pos["A"] == (10, -20) and d.pos["r1"] == (50, -60)
    assert d.graph.nodes["A"]["own_shape"] == "box" and d.graph.nodes["A"]["own_width"] == 40
    assert "own_width" not in d.graph.nodes["A_2"] and d.graph.nodes["A_2"]["of"] == "A"
    assert d.graph.edges["A", "r1"]["arc"] == p.graph.edges["A", "r1"].get("arc")
    assert d.graph.edges["r1", "A_2"]["arc"] == PRODUCTION
    assert d.graph.edges["E", "A"]["arc"] == MODULATION
    assert d.graph.number_of_edges() == 3
    assert d.compartments == {"c": {"box": [0, -150, 200, 0], "label": p.compartments.get("c", "c")}}
