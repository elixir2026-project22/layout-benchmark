"""Reading SBML into one graph."""

from layout_benchmark.graph import read_sbml

from .conftest import _two_compartments


def test_read_sbml(tiny_sbml):
    p = read_sbml(tiny_sbml)
    assert sorted(p.species) == ["A", "B", "C", "E"]
    assert sorted(p.reactions) == ["r1", "r2", "r3"]
    roles = {(u, v): d["role"] for u, v, d in p.graph.edges(data=True)}
    assert roles[("A", "r1")] == "reactant"
    assert roles[("r1", "B")] == "product"
    assert roles[("E", "r1")] == "modifier"


def test_reaction_compartment(tmp_path):
    """For the compound layouts: a reaction within one compartment gets it, a transport gets none, an SBML
    reaction compartment wins."""
    from layout_benchmark.graph import reaction_compartment

    p = _two_compartments(tmp_path)  # r1: A -> B (both cyt); r2: B (cyt) -> X (nuc)
    assert reaction_compartment(p, "r1") == "cyt"
    assert reaction_compartment(p, "r2") is None
    p.graph.nodes["r2"]["compartment"] = "nuc"  # as read from an SBML Level 3 reaction compartment
    assert reaction_compartment(p, "r2") == "nuc"
