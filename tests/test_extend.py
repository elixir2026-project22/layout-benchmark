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
