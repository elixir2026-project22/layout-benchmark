import libsbml
import pytest

from layout_benchmark.graph import read_sbml


def make_sbml(path, reactions, compartments=("c",), species_compartment=None):
    """Write a small SBML model: reactions as (id, reactants, products, modifiers)."""
    doc = libsbml.SBMLDocument(3, 2)
    m = doc.createModel()
    m.setId("tiny")
    for c in compartments:
        comp = m.createCompartment()
        comp.setId(c)
        comp.setConstant(True)
    species = sorted({s for _, r, p, mod in reactions for s in (*r, *p, *mod)})
    for s in species:
        sp = m.createSpecies()
        sp.setId(s)
        sp.setName(s)
        sp.setCompartment((species_compartment or {}).get(s, compartments[0]))
        sp.setHasOnlySubstanceUnits(False)
        sp.setBoundaryCondition(False)
        sp.setConstant(False)
    for rid, reactants, products, modifiers in reactions:
        r = m.createReaction()
        r.setId(rid)
        r.setReversible(False)
        for s in reactants:
            sr = r.createReactant()
            sr.setSpecies(s)
            sr.setConstant(True)
        for s in products:
            sr = r.createProduct()
            sr.setSpecies(s)
            sr.setConstant(True)
        for s in modifiers:
            r.createModifier().setSpecies(s)
    libsbml.writeSBMLToFile(doc, str(path))
    return path


@pytest.fixture
def tiny_sbml(tmp_path):
    """A small cycle: A -> B -> C -> A, with an enzyme E on the first reaction."""
    return make_sbml(
        tmp_path / "tiny.xml",
        [("r1", ["A"], ["B"], ["E"]), ("r2", ["B"], ["C"], []), ("r3", ["C"], ["A"], [])],
    )


def _two_compartments(tmp_path):
    path = make_sbml(
        tmp_path / "two.xml",
        [("r1", ["A"], ["B"], []), ("r2", ["B"], ["X"], [])],
        compartments=("cyt", "nuc"),
        species_compartment={"X": "nuc"},
    )
    return read_sbml(path)


def _escher_map():
    """A small Escher map as VMH draws them: man1p[c] -> man6p[c] by PMANM; ATP drawn twice (a clone); a
    multimarker between the metabolite and the midmarker; PMANM's metabolites include H+, not drawn."""

    def met(bigg, x, y, primary=True):
        name = bigg.split("[")[0].upper()
        return {"node_type": "metabolite", "bigg_id": bigg, "name": name, "x": x, "y": y, "node_is_primary": primary}

    nodes = {
        "1": met("man1p[c]", 0, 0),
        "2": met("man6p[c]", 0, 200),
        "3": {"node_type": "midmarker", "x": 0, "y": 100},
        "4": {"node_type": "multimarker", "x": 0, "y": 50},
        "5": met("atp[c]", 50, 80, False),
        "6": met("atp[c]", 300, 300, False),
    }

    def segment(a, b):
        return {"from_node_id": a, "to_node_id": b, "b1": None, "b2": None}

    reaction = {
        "bigg_id": "PMANM",
        "name": "Phosphomannomutase",
        "reversibility": True,
        "metabolites": [
            {"bigg_id": "man1p[c]", "coefficient": -1},
            {"bigg_id": "atp[c]", "coefficient": -1},
            {"bigg_id": "man6p[c]", "coefficient": 1},
            {"bigg_id": "h[c]", "coefficient": 2},
        ],
        "segments": {"a": segment("1", "4"), "b": segment("4", "3"), "c": segment("3", "2"), "d": segment("5", "3")},
    }
    return [{"map_name": "test"}, {"nodes": nodes, "reactions": {"0": reaction}, "text_labels": {}}]
