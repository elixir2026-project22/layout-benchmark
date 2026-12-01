"""Reference layouts: Escher maps as models, BRENDA's map."""

from layout_benchmark.graph import read_sbml

from .conftest import _escher_map, make_sbml


def test_escher_to_sbml(tmp_path):
    """An Escher map without a model: SBML from its reactions (stoichiometry, compartments from the ids), and the
    map as the reference, matched to the SBML ids, clones and routes kept."""
    import json

    from layout_benchmark.datasets import escher_to_sbml, slug
    from layout_benchmark.reference import reference_drawing

    assert slug("N‑linked protein glycosylation") == "n-linked-protein-glycosylation"
    sbml, reference = escher_to_sbml(_escher_map(), "Test map")
    (tmp_path / "m.xml").write_text(sbml)
    (tmp_path / "m.escher.json").write_text(json.dumps(reference))
    p = read_sbml(tmp_path / "m.xml")
    assert sorted(p.species) == ["M_atp_c", "M_h_c", "M_man1p_c", "M_man6p_c"]
    assert list(p.reactions) == ["R_PMANM"]
    assert p.graph.nodes["M_man1p_c"]["label"] == "MAN1P"
    assert p.compartments == {"C_c": "cytosol"}
    roles = {(u, v): d["role"] for u, v, d in p.graph.edges(data=True)}
    assert roles[("M_atp_c", "R_PMANM")] == "reactant" and roles[("R_PMANM", "M_h_c")] == "product"

    d = reference_drawing(p, tmp_path / "m.escher.json", "escher")
    assert d.has_clones and d.placed() == {"M_atp_c", "M_man1p_c", "M_man6p_c", "R_PMANM"}  # H+ isn't drawn
    pos = d.node_positions()
    assert pos["M_man1p_c"] == (0.0, 0.0) and pos["M_man6p_c"] == (0.0, -200.0) and pos["R_PMANM"] == (0.0, -100.0)
    assert d.routes[("M_man1p_c@1", "R_PMANM")] == [(0.0, -50.0)]  # through the multimarker


def test_brenda_map_reference(tmp_path):
    """The model's pathway on BRENDA's map: the subsystem sharing its reaction ids, metabolites matched by name
    (spelling aside) or as the one left over, directions from the model, clones, the map's sizes, y up."""
    import json

    from layout_benchmark.manifest import load
    from layout_benchmark.reference import reference_drawing

    path = make_sbml(
        tmp_path / "m.xml", [("BR1", ["D-glucose", "ATP"], ["Glc6P"], []), ("BR2", ["Glc6P"], ["F6P"], [])]
    )

    def met(node, name, x, y):
        return {"node_id": node, "brenda_name": name, "display_name": name, "x": x, "y": y, "width": 40, "height": 30}

    def link(node, name):
        return {"node_id": node, "brenda_name": name, "display_name": name}

    def reaction(node, sub, ids, x, y, main, consumed=()):
        return {
            "node_id": node,
            "subsystem": sub,
            "ec_numbers": [],
            "brenda_reaction_ids": ids,
            "layout": {"x": x, "y": y, "width": 60, "height": 30},
            "main_metabolites": main,
            "cofactors": {"consumed": list(consumed), "produced": [], "undirected": []},
        }

    brenda = {
        "reactions": [
            reaction(
                "e1",
                "glycolysis",
                ["BR1"],
                100,
                100,
                [link("m1", "glucose"), link("m2", "glucose 6-phosphate")],
                [link("c1", "ATP")],
            ),
            reaction("e2", "glycolysis", ["BR2"], 100, 300, [link("m2", "glucose 6-phosphate"), link("m3", "F6P")]),
            reaction("e9", "other", ["BR9"], 0, 0, []),
        ],
        "metabolite_nodes": [
            met("m1", "glucose", 100, 0),
            met("m2", "glucose 6-phosphate", 100, 200),
            met("m3", "F6P", 100, 400),
            met("c1", "ATP", 150, 80),
        ],
    }
    (tmp_path / "BRENDA_map_reactions.json").write_text(json.dumps(brenda))
    (tmp_path / "benchmark.yaml").write_text(
        "sets:\n  - name: B\n    models: m.xml\n    reference: BRENDA_map_reactions.json\n"
        "    reference_kind: brenda-map\n"
    )
    _, specs = load(tmp_path / "benchmark.yaml")
    assert specs[0].reference_kind == "brenda-map"
    p = read_sbml(path)
    d = reference_drawing(p, specs[0].reference, "brenda-map")
    assert d.placed() == set(p.graph)  # D-glucose by name, Glc6P as the one left over at BR1
    assert d.pos["BR2"] == (100, -300)  # y up
    g6p = [n for n, a in d.graph.nodes(data="of") if a == "Glc6P"]
    assert g6p == ["Glc6P@m2"]  # one map node shared by both reactions
    assert d.graph.has_edge("BR1", "Glc6P@m2") and d.graph.has_edge("Glc6P@m2", "BR2")  # directions from the model
    assert d.graph.nodes["BR1"]["own_width"] == 60


def test_match_glyphs_falls_back_to_names_for_minerva_exports(tmp_path, tiny_sbml):
    """MINERVA exports keep the reactions' ids but rename the species (species_0, ...): reactions match by id,
    species by name, and a name used twice goes to the glyph linked to the species' reactions."""
    from layout_benchmark.reference import match_glyphs

    def glyph(gid, cls, label=None):
        lab = f'<label text="{label}"/>' if label else ""
        return f'<glyph id="{gid}" class="{cls}">{lab}<bbox x="0" y="0" w="10" h="10"/></glyph>'

    def arc(n, cls, source, target):
        return f'<arc id="a{n}" class="{cls}" source="{source}" target="{target}"/>'

    glyphs = [
        glyph("species_9", "simple chemical", "b"),  # same name as species_1, linked to no reaction
        glyph("species_0", "simple chemical", "A"),
        glyph("species_1", "simple chemical", "B"),
        glyph("species_2", "simple chemical", "C"),
        glyph("species_3", "macromolecule", "E"),
        glyph("r1", "process"),
        glyph("r2", "process"),
        glyph("r3", "process"),
    ]
    arcs = [
        arc(1, "consumption", "species_0", "r1"),
        arc(2, "production", "r1", "species_1"),
        arc(3, "catalysis", "species_3", "r1"),
        arc(4, "consumption", "species_1", "r2"),
        arc(5, "production", "r2", "species_2"),
        arc(6, "consumption", "species_2", "r3"),
        arc(7, "production", "r3", "species_0"),
    ]
    sbgn = tmp_path / "minerva.sbgn"
    sbgn.write_text(
        '<sbgn xmlns="http://sbgn.org/libsbgn/0.2"><map language="process description">'
        + "".join(glyphs + arcs)
        + "</map></sbgn>"
    )
    match = match_glyphs(read_sbml(tiny_sbml), sbgn)
    assert match == {
        "r1": "r1",
        "r2": "r2",
        "r3": "r3",
        "A": "species_0",
        "B": "species_1",
        "C": "species_2",
        "E": "species_3",
    }
