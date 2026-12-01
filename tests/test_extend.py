"""The extension check (issue #18): reduced models, extending them, and how far the shared nodes move."""

from pathlib import Path

import libsbml
import pytest

from layout_benchmark.graph import read_sbml

from .conftest import make_sbml


@pytest.fixture
def chain(tmp_path):
    """r0..r9 over S0..S10, a cofactor X in every reaction."""
    return make_sbml(tmp_path / "chain.xml", [(f"r{i}", [f"S{i}", "X"], [f"S{i + 1}"], []) for i in range(10)])


@pytest.fixture
def two_parts(tmp_path):
    """Two chains of three reactions that share no species."""
    reactions = [(f"a{i}", [f"P{i}"], [f"P{i + 1}"], []) for i in range(3)]
    reactions += [(f"b{i}", [f"Q{i}"], [f"Q{i + 1}"], []) for i in range(3)]
    return make_sbml(tmp_path / "two.xml", reactions)


def test_random_removal_is_reproducible(chain):
    from layout_benchmark.extend import reactions_to_remove

    p = read_sbml(chain)
    first = reactions_to_remove(p, "random", 0.2, seed=0)
    assert first == reactions_to_remove(p, "random", 0.2, seed=0)
    assert len(first) == 2 and set(first) <= set(p.reactions)
    assert first != reactions_to_remove(p, "random", 0.2, seed=1)


def test_tail_removes_a_connected_end(chain):
    from layout_benchmark.extend import reactions_to_remove

    removed = sorted(reactions_to_remove(read_sbml(chain), "tail", 0.3, seed=0), key=lambda r: int(r[1:]))
    numbers = [int(r[1:]) for r in removed]
    assert len(numbers) == 3
    assert numbers == list(range(numbers[0], numbers[0] + 3))  # consecutive: X (in 10 reactions) links nothing
    assert numbers[0] == 0 or numbers[-1] == 9


def test_tail_continues_into_another_part(two_parts):
    from layout_benchmark.extend import reactions_to_remove

    assert len(reactions_to_remove(read_sbml(two_parts), "tail", 0.8, seed=0)) == 5


def test_an_unknown_scenario_is_refused(chain):
    from layout_benchmark.extend import reactions_to_remove

    with pytest.raises(ValueError, match="scenario"):
        reactions_to_remove(read_sbml(chain), "middle", 0.2, seed=0)


def test_reduced_sbml_drops_orphan_species_and_keeps_ids(chain, tmp_path):
    from layout_benchmark.extend import write_reduced

    out = write_reduced(chain, {"r0"}, tmp_path / "reduced.xml")
    p = read_sbml(out)
    assert sorted(p.reactions) == sorted(f"r{i}" for i in range(1, 10))
    assert "S0" not in p.species and {"S1", "X", "S10"} <= set(p.species)
    again = write_reduced(chain, {"r0"}, tmp_path / "again.xml")
    assert out.read_bytes() == again.read_bytes()


def test_reduced_sbml_keeps_no_glyph_of_a_removed_reaction(chain, tmp_path):
    from layout_benchmark.extend import write_reduced

    doc = libsbml.readSBMLFromFile(str(chain))
    doc.enablePackage(libsbml.LayoutExtension.getXmlnsL3V1V1(), "layout", True)
    layout = doc.getModel().getPlugin("layout").createLayout()
    layout.setId("L")
    layout.setDimensions(libsbml.Dimensions(libsbml.LayoutPkgNamespaces(3, 2), 100.0, 100.0))
    for r in doc.getModel().getListOfReactions():
        glyph = layout.createReactionGlyph()
        glyph.setId(f"g_{r.getId()}")
        glyph.setReactionId(r.getId())
    with_layout = tmp_path / "with_layout.xml"
    libsbml.writeSBMLToFile(doc, str(with_layout))

    reduced = libsbml.readSBMLFromFile(str(write_reduced(with_layout, {"r0"}, tmp_path / "reduced.xml")))
    plugin = reduced.getModel().getPlugin("layout")
    glyphs = [
        g.getReactionId()
        for lay in (plugin.getListOfLayouts() if plugin else [])
        for g in lay.getListOfReactionGlyphs()
    ]
    assert "r0" not in glyphs


def test_compare_extension_counts_new_lost_and_kept():
    from layout_benchmark.extend import compare_extension
    from layout_benchmark.reproducibility import shifts

    reduced = {"a": (0.0, 0.0), "b": (3.0, 0.0), "c": (0.0, 4.0), "d": (1.0, 1.0)}
    extended = {"a": (0.0, 0.0), "b": (3.0, 0.0), "c": (3.0, 4.0), "e": (5.0, 5.0), "f": (6.0, 6.0)}
    r = compare_extension(reduced, extended)
    assert (r["nodes_compared"], r["nodes_new"], r["nodes_lost"]) == (3, 2, 1)
    assert r["kept_share"] == pytest.approx(2 / 3)
    assert r["max_shift"] == shifts(reduced, extended)[3].max()


def test_compare_extension_on_clones():
    """Drawn ids (a clone has its own) are compared, as in compare_runs."""
    from layout_benchmark.extend import compare_extension

    reduced = {"m1": (0.0, 0.0), "m1__2": (5.0, 0.0), "r1": (0.0, 5.0)}
    extended = {"m1": (0.0, 0.0), "r1": (0.0, 5.0), "m1__2": (5.0, 0.0), "m1__3": (9.0, 9.0)}
    r = compare_extension(reduced, extended)
    assert (r["nodes_compared"], r["nodes_new"], r["nodes_lost"], r["kept_share"]) == (3, 1, 0, 1.0)


def test_procrustes_is_zero_for_a_moved_copy():
    from layout_benchmark.extend import compare_extension

    reduced = {"a": (0.0, 0.0), "b": (3.0, 0.0), "c": (0.0, 4.0)}
    r = compare_extension(reduced, {k: (x + 100.0, y) for k, (x, y) in reduced.items()})
    assert r["procrustes"] == pytest.approx(0.0, abs=1e-12) and r["kept_share"] == 0.0


def test_compare_extension_with_too_few_shared_nodes():
    from layout_benchmark.extend import compare_extension

    r = compare_extension({"a": (0, 0), "b": (1, 1)}, {"a": (0, 0), "b": (1, 1), "c": (2, 2)})
    assert r["max_shift"] is None and r["kept_share"] is None and r["nodes_compared"] == 2


def test_relayout_rows(chain):
    from layout_benchmark.extend import COLUMNS, check

    rows = list(check([chain], ["networkx-spring", "graphviz-neato"], seed=0, timeout=120))
    assert len(rows) == 4 and {r["mode"] for r in rows} == {"relayout"}
    assert {(r["layout"], r["scenario"]) for r in rows} == {
        (lay, s) for lay in ("networkx-spring", "graphviz-neato") for s in ("tail", "random")
    }
    for r in rows:
        assert list(r) == COLUMNS and not r["error"], r
        assert r["removed"] == 2 and r["reactions"] == 10 and r["nodes_new"] > 0
        assert isinstance(r["score"], (int, float)) and r["hard_passed"].count("/") == 1


def test_a_failing_layout_gives_an_error_row(chain, monkeypatch):
    from layout_benchmark import layouts
    from layout_benchmark.extend import check

    def broken(pathway, seed):
        raise RuntimeError("broken")

    monkeypatch.setitem(layouts.LAYOUTS, "broken", broken)
    rows = list(check([chain], ["broken", "networkx-spring"], scenarios=("random",), timeout=120))
    assert [r["layout"] for r in rows] == ["broken", "networkx-spring"]
    assert "broken" in rows[0]["error"] and rows[0]["max_shift"] is None
    assert not rows[1]["error"] and rows[1]["max_shift"] is not None


def test_native_only_where_a_tool_has_it(chain):
    from layout_benchmark.extend import check

    assert list(check([chain], ["networkx-spring"], modes=("native",))) == []


def test_too_small_model(tiny_sbml):
    from layout_benchmark.extend import check

    rows = list(check([tiny_sbml], ["networkx-spring"]))
    assert [(r["scenario"], r["mode"], r["error"]) for r in rows] == [
        ("tail", "relayout", "too small"),
        ("random", "relayout", "too small"),
    ]


@pytest.mark.skipif(
    not (
        __import__("layout_benchmark.external", fromlist=["TOOLS_DIR"]).TOOLS_DIR / "small-pathway-layout" / ".venv"
    ).exists(),
    reason="small-pathway-layout is not set up in .tools/",
)
def test_native_small_pathway_layout_keeps_the_previous_positions(chain):
    from layout_benchmark.extend import check

    rows = list(check([chain], ["small-pathway-layout"], modes=("native",), scenarios=("tail",), timeout=300))
    assert len(rows) == 1 and not rows[0]["error"], rows
    assert rows[0]["kept_share"] == 1.0


def test_the_reduced_model_keeps_its_companion_files(chain, tmp_path):
    """Review: ecmapper reads <stem>.json next to the model (BiGG subsystems); the reduced model must have it too, or
    the two runs compared are configured differently."""
    from layout_benchmark.extend import write_reduced

    chain.with_suffix(".json").write_text('{"subsystems": {}}')
    out = write_reduced(chain, {"r0"}, tmp_path / "reduced" / chain.name)
    assert out.with_suffix(".json").read_text() == '{"subsystems": {}}'


def test_reduced_sbml_drops_references_to_removed_reactions(chain, tmp_path):
    """Review: an FBC objective or a group member pointing at a removed reaction is left dangling otherwise
    (libsbml consistency errors; FBA tools may refuse the file)."""
    from layout_benchmark.extend import write_reduced

    doc = libsbml.readSBMLFromFile(str(chain))
    doc.enablePackage(libsbml.FbcExtension.getXmlnsL3V1V2(), "fbc", True)
    doc.enablePackage(libsbml.GroupsExtension.getXmlnsL3V1V1(), "groups", True)
    doc.setPackageRequired("fbc", False)
    doc.setPackageRequired("groups", False)
    fbc = doc.getModel().getPlugin("fbc")
    fbc.setStrict(False)
    objective = fbc.createObjective()
    objective.setId("obj")
    objective.setType("maximize")
    fbc.setActiveObjectiveId("obj")
    for rid in ("r0", "r5"):
        flux = objective.createFluxObjective()
        flux.setReaction(rid)
        flux.setCoefficient(1.0)
    group = doc.getModel().getPlugin("groups").createGroup()
    group.setId("subsystem")
    group.setKind("partonomy")
    for rid in ("r0", "r5"):
        group.createMember().setIdRef(rid)
    rich = tmp_path / "rich.xml"
    libsbml.writeSBMLToFile(doc, str(rich))

    reduced = libsbml.readSBMLFromFile(str(write_reduced(rich, {"r0"}, tmp_path / "reduced.xml")))
    model = reduced.getModel()
    fluxes = [
        f.getReaction() for o in model.getPlugin("fbc").getListOfObjectives() for f in o.getListOfFluxObjectives()
    ]
    members = [m.getIdRef() for g in model.getPlugin("groups").getListOfGroups() for m in g.getListOfMembers()]
    assert fluxes == ["r5"] and members == ["r5"]


def test_kept_share_follows_kept_in_place():
    """Issue #18 (Carissa): the share kept in place is metrics.kept_in_place without alignment, within 1% of the
    diagonal, so the table follows the benchmark's one definition."""
    from layout_benchmark.extend import compare_extension

    reduced = {"a": (0.0, 0.0), "b": (100.0, 0.0), "c": (0.0, 100.0)}
    extended = {"a": (0.5, 0.0), "b": (100.0, 0.0), "c": (0.0, 103.0)}  # a: 0.35% of the diagonal, c: 2.1%
    assert compare_extension(reduced, extended)["kept_share"] == pytest.approx(2 / 3)


def test_tail_does_not_link_through_listed_cofactors(tmp_path):
    """Issue #18 (Carissa): the project's cofactor list (rules.COFACTORS) doesn't link reactions either, even when a
    cofactor is in few reactions (ATP in two here); an ordinary species in two reactions does."""
    from layout_benchmark.extend import _reaction_graph
    from layout_benchmark.rules import COFACTORS

    assert "atp" in COFACTORS
    chain = [(f"r{i}", [f"S{i}"], [f"S{i + 1}"], []) for i in range(10)]
    chain[0] = ("r0", ["S0", "atp"], ["S1"], [])
    chain[5] = ("r5", ["S5", "atp"], ["S6"], [])
    p = read_sbml(make_sbml(tmp_path / "atp.xml", chain))
    links = _reaction_graph(p, sorted(p.reactions))
    assert not links.has_edge("r0", "r5")
    assert links.has_edge("r0", "r1")


def test_open_meta_maps_extends_with_its_previous_result(chain, tmp_path, monkeypatch):
    """Issue #18 (Carissa): Open Meta Maps has a --previous mode too; the full model's run gets the reduced run's
    result JSON."""
    import subprocess

    from layout_benchmark import external
    from layout_benchmark.drawing import Drawing
    from layout_benchmark.extend import NATIVE

    calls = []

    def fake_run(args, **kwargs):
        calls.append(args)
        out = Path(args[args.index("--out") + 1])
        out.mkdir(parents=True, exist_ok=True)
        (out / f"OpenMetaMaps_{Path(args[args.index('--gem') + 1]).stem}_result.json").write_text("{}")
        return subprocess.CompletedProcess(args, 0, "", "")

    monkeypatch.setattr(external, "_python", lambda name: Path("/usr/bin/python3"))
    monkeypatch.setattr(external.subprocess, "run", fake_run)
    monkeypatch.setattr(external, "_escher_file", lambda pathway, path, result: Drawing.__new__(Drawing))
    p = read_sbml(chain)
    assert NATIVE["open-meta-maps"] is external.open_meta_maps_extended
    external.open_meta_maps_extended(p, p, 0)
    first, second = calls
    assert "--previous" not in first
    first_result = Path(first[first.index("--out") + 1]) / "OpenMetaMaps_chain_result.json"
    assert second[second.index("--previous") + 1] == str(first_result)
    assert first[first.index("--out") + 1] != second[second.index("--out") + 1]


def _escher_like(nodes, edges):
    """A drawing as Escher tools give one: drawn ids carry the map's node numbers (``S1@3``), ``of`` the model id."""
    import networkx as nx

    from layout_benchmark.drawing import Drawing

    g = nx.DiGraph()
    for did, of, xy in nodes:
        g.add_node(did, of=of)
    g.add_edges_from(edges)
    return Drawing(graph=g, pos={did: xy for did, _, xy in nodes})


def test_escher_drawings_are_matched_by_model_node_not_by_map_number():
    """Found running small-pathway-layout's --previous: the extended map renumbers its nodes (S2@3 becomes S2@4), so
    drawn ids don't match across the two drawings. Nodes drawn once match by model id; clones by model id and the
    reactions they are attached to (a cofactor's clone per reaction)."""
    from layout_benchmark.extend import matched_positions

    reduced = _escher_like(
        [
            ("S1@1", "S1", (0, 0)),
            ("r1", "r1", (5, 0)),
            ("S2@3", "S2", (10, 0)),
            ("X@4", "X", (5, 5)),
            ("r2", "r2", (15, 0)),
            ("X@6", "X", (15, 5)),
            ("S3@7", "S3", (20, 0)),
        ],
        [("S1@1", "r1"), ("r1", "S2@3"), ("X@4", "r1"), ("S2@3", "r2"), ("X@6", "r2"), ("r2", "S3@7")],
    )
    extended = _escher_like(
        [
            ("S1@2", "S1", (0, 0)),
            ("r1", "r1", (5, 0)),
            ("S2@4", "S2", (10, 0)),
            ("X@9", "X", (15, 5)),
            ("X@8", "X", (5, 5)),
            ("r2", "r2", (15, 0)),
            ("S3@5", "S3", (20, 0)),
            ("r3", "r3", (25, 0)),
        ],
        [("S1@2", "r1"), ("r1", "S2@4"), ("X@8", "r1"), ("S2@4", "r2"), ("X@9", "r2"), ("r2", "S3@5"), ("S3@5", "r3")],
    )
    a, b = matched_positions(reduced, extended)
    assert set(a) == set(b) - {("r3",)} and len(a) == 7
    assert all(a[k] == b[k] for k in a)  # nothing moved


def test_a_translated_map_is_kept_after_alignment():
    """Found on the gallery: small-pathway-layout's --previous keeps the map but can move it as a whole (its Escher
    canvas grows); kept_share (unaligned, as asked in #18) is then 0, kept_share_aligned (a uniform scale and a
    translation, metrics.kept_in_place(align=True)) says the map was kept."""
    from layout_benchmark.extend import COLUMNS, compare_extension

    reduced = {("a",): (0.0, 0.0), ("b",): (40.0, 0.0), ("c",): (0.0, 30.0), ("d",): (40.0, 30.0)}
    extended = {k: (x + 70.0, y - 20.0) for k, (x, y) in reduced.items()} | {("e",): (200.0, 0.0)}
    r = compare_extension(reduced, extended)
    assert r["kept_share"] == 0.0 and r["kept_share_aligned"] == 1.0
    assert COLUMNS.index("kept_share_aligned") == COLUMNS.index("kept_share") + 1


def _previous_without(pathway, missing):
    """Hand-made positions for every node but ``missing``, on a 60 x 80 box (diagonal 100)."""
    nodes = sorted(n for n in pathway.graph if n not in missing)
    return {n: (60.0 * (i % 4) / 3, 80.0 * (i // 4) / ((len(nodes) - 1) // 4)) for i, n in enumerate(nodes)}


def _near(a, b, distance):
    return ((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2) ** 0.5 <= distance


def test_start_positions_keep_the_previous_and_place_new_next_to_neighbours(chain):
    from layout_benchmark.extend import start_positions

    p = read_sbml(chain)
    previous = _previous_without(p, {"r9", "S10"})
    start = start_positions(p, previous, seed=0)
    assert set(start) == set(p.graph)
    assert all(start[n] == previous[n] for n in previous)
    mean = tuple((previous["S9"][i] + previous["X"][i]) / 2 for i in (0, 1))
    assert _near(start["r9"], mean, 5.0)  # wave 1: S9 and X placed; 5% of the diagonal (100)
    assert _near(start["S10"], start["r9"], 5.0)  # wave 2: next to r9


def test_start_positions_are_deterministic_for_the_seed(chain):
    from layout_benchmark.extend import start_positions

    p = read_sbml(chain)
    previous = _previous_without(p, {"r9", "S10"})
    assert start_positions(p, previous, seed=0) == start_positions(p, previous, seed=0)
    assert start_positions(p, previous, seed=0)["r9"] != start_positions(p, previous, seed=1)["r9"]


def test_a_new_part_with_no_placed_neighbour_starts_near_the_centroid(tmp_path):
    from layout_benchmark.extend import start_positions

    reactions = [(f"r{i}", [f"S{i}"], [f"S{i + 1}"], []) for i in range(10)] + [("z0", ["Z0"], ["Z1"], [])]
    p = read_sbml(make_sbml(tmp_path / "parts.xml", reactions))
    previous = _previous_without(p, {"z0", "Z0", "Z1"})
    centroid = tuple(sum(xy[i] for xy in previous.values()) / len(previous) for i in (0, 1))
    start = start_positions(p, previous, seed=0)
    assert all(_near(start[n], centroid, 10.0) for n in ("z0", "Z0", "Z1"))


def _chain(tmp_path):
    return read_sbml(make_sbml(tmp_path / "chain.xml", [(f"r{i}", [f"S{i}"], [f"S{i + 1}"], []) for i in range(6)]))


def _given(pathway):
    """Positions for two thirds of the nodes (the rest are new)."""
    nodes = sorted(pathway.graph)
    return {n: (float(3 * i), float(i % 3)) for i, n in enumerate(nodes) if i % 3}


def test_networkx_spring_pinned_keeps_every_given_node(tmp_path):
    """Issue #18: pinned, the given nodes stay exactly where they were; the default run is unchanged."""
    import networkx as nx

    from layout_benchmark.layouts import LAYOUTS

    p = _chain(tmp_path)
    given = _given(p)
    pos = LAYOUTS["networkx-spring"](p, 0, previous=given, pinned=set(given))
    assert set(pos) == set(p.graph) and all(pos[n] == given[n] for n in given)
    default = {n: (float(x), float(y)) for n, (x, y) in nx.spring_layout(p.undirected(), seed=0).items()}
    assert LAYOUTS["networkx-spring"](p, 0) == default


def _spaced(pathway):
    """Two thirds of the nodes at realistic spacing for Graphviz (points; boxes are 60 x 24)."""
    return {n: (100.0 * x, 50.0 * y) for n, (x, y) in _given(pathway).items()}


def test_graphviz_default_payload_is_unchanged(tmp_path):
    from layout_benchmark.layouts import _graphviz_graph

    graph, _ = _graphviz_graph("neato", _chain(tmp_path), 0)
    assert "inputscale" not in graph["graph"] and all(len(n) == 3 for n in graph["nodes"])


def test_graphviz_payload_carries_previous_positions(tmp_path):
    from layout_benchmark.layouts import _graphviz_graph

    p = _chain(tmp_path)
    given = _spaced(p)
    for pinned, mark in (((), ""), (set(given), "!")):
        graph, ids = _graphviz_graph("neato", p, 0, previous=given, pinned=pinned)
        assert graph["graph"]["inputscale"] == "72"
        by_id = {n[0]: n for n in graph["nodes"]}
        for n, (x, y) in given.items():
            assert by_id[ids[n]][3] == f"{x},{y}{mark}"
        assert all(len(by_id[ids[n]]) == 3 for n in p.graph if n not in given)


def test_graphviz_neato_pinned_keeps_the_given_shape(tmp_path):
    """neato pins the given nodes but moves its whole output (it translates it to its own origin)."""
    from layout_benchmark.extend import compare_extension
    from layout_benchmark.layouts import LAYOUTS

    p = _chain(tmp_path)
    given = _spaced(p)
    pos = LAYOUTS["graphviz-neato"](p, 0, previous=given, pinned=set(given))
    r = compare_extension(given, {n: pos[n] for n in given})
    assert r["procrustes"] < 1e-9 and r["kept_share_aligned"] == 1.0


@pytest.mark.skipif(
    not (Path(__file__).parents[1] / "src" / "layout_benchmark" / "js" / "node_modules").exists(),
    reason="cytoscape.js layouts need npm ci in js/",
)
def test_cytoscape_fcose_pinned_keeps_every_given_node(tmp_path):
    """Issue #18: fCoSE's fixedNodeConstraint keeps the given nodes; positions go to cytoscape.js y-down and come
    back y-up."""
    from layout_benchmark.layouts import LAYOUTS

    p = _chain(tmp_path)
    given = _spaced(p)
    pos = LAYOUTS["cytoscape-fcose"](p, 0, previous=given, pinned=set(given))
    assert set(pos) == set(p.graph)
    for n, (x, y) in given.items():
        assert pos[n] == pytest.approx((x, y), abs=1e-6), n


_SUPPORTED = {
    ("networkx-spring", "pinned"),
    ("graphviz-neato", "warm"),
    ("graphviz-neato", "pinned"),
    ("cytoscape-fcose", "pinned"),
}


def test_warm_and_pinned_rows_only_where_supported(chain):
    """The spike (#18): only these libraries honour start positions or pins; other layouts get no such rows."""
    from layout_benchmark.extend import EXTENSIONS, check

    assert set(EXTENSIONS) == _SUPPORTED
    layouts = ["networkx-spring", "graphviz-neato", "cytoscape-fcose", "graphviz-dot", "cytoscape-fcose-compartments"]
    rows = list(check([chain], layouts, modes=("warm", "pinned"), scenarios=("tail",), timeout=120))
    assert {(r["layout"], r["mode"]) for r in rows} == _SUPPORTED and len(rows) == 4
    assert all(not r["error"] for r in rows), rows


def test_pinned_rows_keep_the_reduced_drawing(chain):
    from layout_benchmark.extend import check

    layouts = ["networkx-spring", "graphviz-neato", "cytoscape-fcose"]
    rows = list(check([chain], layouts, modes=("pinned",), scenarios=("tail", "random"), timeout=120))
    assert len(rows) == 6
    for r in rows:
        assert r["kept_share_aligned"] == 1.0, r
        if r["layout"] != "graphviz-neato":  # neato translates its output
            assert r["max_shift"] == pytest.approx(0.0, abs=1e-9), r


@pytest.mark.parametrize("name", ["networkx-spring", "graphviz-neato", "cytoscape-fcose"])
def test_pinned_holds_the_old_nodes_and_lays_out_the_new(name, tmp_path):
    """Review: pinned must hold only the reduced drawing's nodes; the library places the new ones (they move away
    from their start). Pinning every start position made the library do nothing."""
    from layout_benchmark.extend import _extended, start_positions

    if name == "cytoscape-fcose" and not (Path(__file__).parents[1] / "src/layout_benchmark/js/node_modules").exists():
        pytest.skip("cytoscape.js layouts need npm ci in js/")
    p = _chain(tmp_path)
    old = _spaced(p)
    start = start_positions(p, old, 0)
    drawing = _extended(name, "pinned", p, 0, old)
    new = [n for n in p.graph if n not in old]
    # neato translates its whole output: compare the new nodes after the old ones' common shift
    dx = sum(drawing.pos[n][0] - old[n][0] for n in old) / len(old)
    dy = sum(drawing.pos[n][1] - old[n][1] for n in old) / len(old)
    moved = [abs(drawing.pos[n][0] - dx - start[n][0]) + abs(drawing.pos[n][1] - dy - start[n][1]) for n in new]
    assert max(moved) > 1.0, moved
    r = compare_shape(old, {n: drawing.pos[n] for n in old})
    assert r["procrustes"] < 1e-9 and r["kept_share_aligned"] == 1.0


def compare_shape(a, b):
    from layout_benchmark.extend import compare_extension

    return compare_extension(a, b)


def test_start_positions_spread_new_nodes_when_the_previous_drawing_is_one_point(chain):
    """Review (minor): a previous drawing with no extent (one node, or all at one point) gave a radius of 0, so new
    siblings started on top of each other."""
    from layout_benchmark.extend import start_positions

    p = read_sbml(chain)
    previous = {"S5": (3.0, 3.0)}
    start = start_positions(p, previous, seed=0)
    new = [n for n in p.graph if n != "S5"]
    assert len({start[n] for n in new}) == len(new)


def test_the_reduced_drawing_is_laid_out_once_per_layout_and_scenario(chain, monkeypatch):
    """Review (minor): relayout, warm and pinned rows share the reduced drawing instead of laying it out again."""
    from layout_benchmark import extend

    calls = []
    real = extend.run_layout

    def counting(name, pathway, **kwargs):
        calls.append((name, len(pathway.reactions)))
        return real(name, pathway, **kwargs)

    monkeypatch.setattr(extend, "run_layout", counting)
    rows = list(extend.check([chain], ["networkx-spring"], modes=("relayout", "pinned"), scenarios=("tail",)))
    assert len(rows) == 2 and not any(r["error"] for r in rows)
    assert sorted(calls) == [("networkx-spring", 8), ("networkx-spring", 10)]  # reduced once, full once


def test_a_high_fraction_leaves_at_least_one_reaction(chain):
    """#59 review (minor): round(0.95 x 10) is 10, which left an empty model; at most n - 1 reactions go."""
    from layout_benchmark.extend import reactions_to_remove

    p = read_sbml(chain)
    for scenario in ("tail", "random"):
        assert len(reactions_to_remove(p, scenario, 0.95, seed=0)) == 9


def test_a_model_that_cannot_be_reduced_gets_error_rows_and_the_run_goes_on(chain, tiny_sbml, monkeypatch, tmp_path):
    """#59 review (minor): a failure while preparing one model's reduced versions stopped the whole command."""
    from layout_benchmark import extend

    other = make_sbml(tmp_path / "other.xml", [(f"q{i}", [f"T{i}"], [f"T{i + 1}"], []) for i in range(6)])
    real = extend.write_reduced

    def fails_for_chain(source, remove, out):
        if source.name == "chain.xml":
            raise RuntimeError("cannot write")
        return real(source, remove, out)

    monkeypatch.setattr(extend, "write_reduced", fails_for_chain)
    rows = list(extend.check([chain, other], ["networkx-spring"], scenarios=("random",)))
    assert [(r["model"], bool(r["error"])) for r in rows] == [("chain", True), ("other", False)]
    assert "cannot write" in rows[0]["error"]


def test_write_reduced_refuses_ids_it_cannot_remove(chain, tmp_path):
    """#59 review (minor): an id that is not an SBML reaction (an SBML-qual transition, say) was silently kept while
    the row reported it removed."""
    from layout_benchmark.extend import write_reduced

    with pytest.raises(ValueError, match="no_such_reaction"):
        write_reduced(chain, {"r0", "no_such_reaction"}, tmp_path / "reduced.xml")


# the report's section (#18, part 3)


def _write_extend(out: Path, rows: list[dict]) -> None:
    import csv

    from layout_benchmark.extend import COLUMNS

    with (out / "extend.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=COLUMNS)
        w.writeheader()
        for r in rows:
            w.writerow(dict.fromkeys(COLUMNS, "") | r)


def _results(models=("m",)) -> list[dict]:
    rows = [
        {"model": m, "layout": layout, "seconds": "1", "crossings": "1", "species": "2", "reactions": "1", "edges": "2"}
        for m in models
        for layout in ("graphviz-neato", "networkx-spring")
    ]
    return rows


def _ext(model, layout, scenario, mode, **values) -> dict:
    return {"model": model, "layout": layout, "scenario": scenario, "mode": mode} | {
        k: str(v) for k, v in values.items()
    }


def test_report_shows_the_extension_check_only_where_it_was_run(tmp_path):
    from layout_benchmark.report import write_report

    index = write_report(tmp_path, _results()).read_text()
    assert "Building on a previous layout" not in index
    assert "Building on a previous layout" not in (tmp_path / "summary.html").read_text()
    _write_extend(
        tmp_path,
        [
            _ext(
                "m",
                "graphviz-neato",
                "tail",
                "relayout",
                median_shift=0.31,
                kept_share=0,
                kept_share_aligned=0.5,
                score=70,
            ),
            _ext("m", "graphviz-neato", "tail", "warm", error="RuntimeError: boom"),
        ],
    )
    index = write_report(tmp_path, _results()).read_text()
    section = index[index.index("Building on a previous layout") :]
    assert '<td data-v="0.31">0.31</td>' in section
    assert '<td data-v="0">0</td>' in section and '<td data-v="0.5">0.5</td>' in section
    assert section.count('<td data-v="" title="RuntimeError: boom">failed</td>') == 4
    table = section.split("</table>")[0]
    heads = table.count("<th ")
    assert all(row.count("<td") == heads for row in table.split("<tbody>")[1].split("</tr>")[:-1])
    assert "networkx-spring" not in section.split("</table>")[0]  # no row for a layout the check didn't run


def test_summary_takes_the_median_over_the_models_per_layout_mode_and_scenario(tmp_path):
    from layout_benchmark.report import write_report

    _write_extend(
        tmp_path,
        [
            _ext("a", "graphviz-neato", "tail", "relayout", median_shift=0.1, kept_share_aligned=1, score=60),
            _ext("b", "graphviz-neato", "tail", "relayout", median_shift=0.3, kept_share_aligned=0, score=80),
            _ext("b", "graphviz-neato", "random", "relayout", median_shift=0.9),
            _ext("a", "graphviz-neato", "tail", "pinned", error="Timeout"),
        ],
    )
    write_report(tmp_path, _results(("a", "b")))
    summary = (tmp_path / "summary.html").read_text()
    section = summary[summary.index("Building on a previous layout") :]
    tail = section[section.index("<td>tail</td><td>relayout</td>") :].split("</tr>")[0]
    assert (
        '<td data-v="0.2">0.2</td>' in tail
        and '<td data-v="0.5">0.5</td>' in tail
        and '<td data-v="70">70</td>' in tail
    )
    assert '<td data-v="2">2</td><td data-v="0">0</td>' in tail  # models measured, failed
    pinned = section[section.index("<td>tail</td><td>pinned</td>") :].split("</tr>")[0]
    assert '<td data-v="0">0</td><td data-v="1">1</td>' in pinned


def test_read_extend_refuses_a_row_twice(tmp_path):
    from layout_benchmark.report_extend import read_extend

    assert read_extend(tmp_path) == []
    row = _ext("m", "graphviz-neato", "tail", "relayout", median_shift=0.1)
    _write_extend(tmp_path, [row, row])
    with pytest.raises(ValueError, match="twice"):
        read_extend(tmp_path)


def test_publish_copies_the_extension_check(tmp_path):
    from click.testing import CliRunner

    from layout_benchmark.__main__ import main
    from layout_benchmark.runner import write_results

    out, site = tmp_path / "run", tmp_path / "site"
    out.mkdir()
    write_results(out, _results())
    _write_extend(out, [_ext("m", "graphviz-neato", "tail", "relayout", median_shift=0.31)])
    result = CliRunner().invoke(main, ["publish", str(out), str(site)])
    assert result.exit_code == 0, result.output
    assert (site / "run" / "extend.csv").exists()
    assert "Building on a previous layout" in (site / "run" / "index.html").read_text()


def test_a_model_that_failed_shows_as_failed_rows(tmp_path):
    """The rows ``extend`` writes for a model it couldn't read or reduce: every key filled, so read without a clash."""
    from layout_benchmark.extend import _error_rows
    from layout_benchmark.report_extend import read_extend, summary_table

    runs = [("graphviz-neato", "relayout"), ("graphviz-neato", "warm")]
    rows = list(_error_rows("m", 0.2, 0, 10, ["tail", "random"], runs, "reduce: ValueError: x"))
    _write_extend(tmp_path, rows)
    read = read_extend(tmp_path)
    assert len(read) == 4
    summary = summary_table(read)
    assert summary.count('<td data-v="0">0</td><td data-v="1">1</td>') == 4
