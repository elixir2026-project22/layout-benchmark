"""Drawings and the SVG renderer: round trips, node sizes, compartments, the picture scale."""

import re

import pytest

from layout_benchmark.drawing import SPACING
from layout_benchmark.graph import read_sbml
from layout_benchmark.layouts import layout

from .conftest import _two_compartments, make_sbml


def test_json_round_trip(tiny_sbml):
    from layout_benchmark.drawing import Drawing
    from layout_benchmark.render import to_svg

    d = layout("graphviz-dot", read_sbml(tiny_sbml))
    back = Drawing.from_json(d.to_json())
    assert to_svg(back.normalised()) == to_svg(d.normalised())


def test_node_size_does_not_depend_on_label(tmp_path):
    """Nodes have a fixed size per SBGN class; a long label is cut, the node does not grow."""
    from layout_benchmark.render import to_svg

    short = read_sbml(make_sbml(tmp_path / "a.xml", [("r", ["S"], ["P"], [])]))
    long_name = read_sbml(make_sbml(tmp_path / "b.xml", [("r", ["S" * 80], ["P"], [])]))
    assert short.graph.nodes["S"]["width"] == long_name.graph.nodes["S" * 80]["width"]
    svg = to_svg(layout("graphviz-neato", long_name))
    shown = re.findall(r"<text[^>]*>([^<]*)", svg)  # the visible label text, without its tooltip
    assert "S" * 80 not in shown
    assert any(t.startswith("SSS") and t.endswith("…") for t in shown)


def test_compartment_colours_and_legend(tmp_path):
    from layout_benchmark.render import PALETTE, compartment_colours, to_svg

    p = _two_compartments(tmp_path)
    colours = compartment_colours(p)
    assert colours == {"cyt": PALETTE[0], "nuc": PALETTE[1]}  # the larger compartment first
    svg = to_svg(layout("graphviz-neato", p).normalised(), "two", p)
    assert f'fill="{PALETTE[1]}"' in svg  # X, in the nucleus
    assert ">nuc</text>" in svg  # the legend
    single = read_sbml(make_sbml(tmp_path / "one.xml", [("r", ["S"], ["P"], [])]))
    assert compartment_colours(single) == {}


def test_compartment_boxes_round_trip(tmp_path):
    from layout_benchmark.drawing import Drawing
    from layout_benchmark.render import to_svg

    p = _two_compartments(tmp_path)
    d = layout("graphviz-dot", p)
    d.compartments = {"nuc": {"box": [0.0, 0.0, 100.0, 50.0], "label": "nucleus"}}
    back = Drawing.from_json(d.to_json())
    assert back.compartments == d.compartments
    scaled = back.normalised()
    x0, y0, x1, y1 = scaled.compartments["nuc"]["box"]
    assert (x1 - x0) / (y1 - y0) == pytest.approx(2.0)  # scaled with the nodes
    assert ">nucleus</text>" in to_svg(scaled, "two", p)


def _drawing(n_species, n_reactions, spacing=100.0):
    """A row of species (48 wide) and reactions (10 wide), ``spacing`` apart."""
    import networkx as nx

    from layout_benchmark.drawing import Drawing

    g = nx.DiGraph()
    pos = {}
    for i in range(n_species + n_reactions):
        kind = "species" if i < n_species else "reaction"
        n = f"n{i}"
        g.add_node(n, of=n, kind=kind, label=n, width=48.0 if kind == "species" else 10.0, height=24.0)
        pos[n] = (i * spacing, 0.0)
    return Drawing(graph=g, pos=pos)


def test_scale_uses_species_width():
    """Nearest neighbours SPACING species widths apart, however many reactions there are."""
    few, many = _drawing(4, 2), _drawing(2, 6)
    assert few.scale_factor() == pytest.approx(SPACING * 48 / 100)
    assert many.scale_factor() == pytest.approx(SPACING * 48 / 100)  # was 10-wide reactions' median
