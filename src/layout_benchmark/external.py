"""External layout tools, each run in its own environment under ``.tools/`` (see the README):

- MetaCarto 2 (https://github.com/forxhunter/MetaCarto, CC BY 4.0): constructive layout for metabolic networks
  (pathways drawn one by one, then packed on one canvas), read through COBRApy, written as an Escher map.
- sbml2map (https://github.com/elixir2026-project22/sbml2map, formerly sbml2escher): constraint-based grid layout
  (an exact optimisation, heuristic placement on large models), written as an Escher map.
- ecmapper (https://github.com/elixir2026-project22/ecmapper, GPL-3.0): draft maps from the BRENDA pathway map,
  matched by EC number; the subsystems arranged with few crossing links, or packed. An Escher map.
- automatic_layout_following_our_rules
  (https://github.com/elixir2026-project22/automatic_layout_following_our_rules): the project's layout
  rules (cycles as rings, pathways as layered backbones, cofactors written in the reaction box). An Escher map.
- Open Meta Maps (https://github.com/elixir2026-project22/Open-Meta-Maps): Atlas match + Bézier completion
  via ``project.py compose``, written as an Escher map.

Escher maps are read back as a ``Drawing`` (``escher_drawing``): every metabolite node, clones included, and
every reaction (at its midmarker), with each participant's edge routed through the map's markers as drawn.
COBRApy drops SBML's ``M_`` / ``R_`` id prefixes, and sbml2map also decodes the ``__45__`` escapes (``glc__45__D``:
``glc-D``); ids are matched in all these forms.
"""

from __future__ import annotations

import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

import networkx as nx

from .drawing import Drawing
from .graph import CONSUMPTION, PRODUCTION, REACTION, SPECIES, Pathway

# Escher's default sizes (escher 1.8: primary_metabolite_radius, secondary_metabolite_radius, marker_radius)
ESCHER_RADIUS = {"primary": 20.0, "secondary": 10.0, "marker": 5.0}

TOOLS_DIR = Path(__file__).resolve().parents[2] / ".tools"


def _id_lookup(pathway: Pathway) -> dict[str, str]:
    """Escher / COBRApy id -> SBML id."""
    lookup = {}
    for n in pathway.graph:
        lookup[n] = n
        for prefix in ("M_", "R_"):
            if n.startswith(prefix):
                lookup.setdefault(n[len(prefix) :], n)
    for alias, n in list(lookup.items()):  # SBML's escapes of characters ids can't hold: __45__ is "-"
        lookup.setdefault(re.sub(r"__(\d+)__", lambda m: chr(int(m.group(1))), alias), n)
    return lookup


def escher_drawing(pathway: Pathway, escher_map: list | dict) -> Drawing:
    """The drawing of an Escher map (y up): its metabolite nodes (clones included; non-primary ones smaller), its
    reactions at their midmarkers (a reaction drawn more than once: clones), and an edge per drawn participant,
    routed through the segment markers."""
    body = escher_map[1] if isinstance(escher_map, list) else escher_map
    nodes = body["nodes"]
    lookup = _id_lookup(pathway)
    g = nx.DiGraph()
    pos = {}
    routes = {}

    def xy(node):
        return float(node["x"]), -float(node["y"])

    drawn = {}  # escher node id -> drawing node id
    for nid, node in nodes.items():
        if node.get("node_type") != "metabolite" or node.get("bigg_id") not in lookup:
            continue
        if pathway.graph.nodes[lookup[node["bigg_id"]]]["kind"] != SPECIES:  # an id that is a reaction's
            continue
        sid = lookup[node["bigg_id"]]
        primary = bool(node.get("node_is_primary"))
        d = pathway.graph.nodes[sid]
        scale = 1.0 if primary else 0.6  # Escher draws secondary clones (cofactors) smaller
        radius = ESCHER_RADIUS["primary" if primary else "secondary"]
        did = f"{sid}@{nid}"
        g.add_node(
            did,
            of=sid,
            kind=SPECIES,
            label=d["label"],
            sbgn=d.get("sbgn"),
            width=d["width"] * scale,
            height=d["height"] * scale,
            primary=primary,
            own_shape="circle",
            own_width=2 * radius,
            own_height=2 * radius,
        )
        pos[did] = xy(node)
        drawn[nid] = did

    for key, reaction in body["reactions"].items():
        rid = lookup.get(reaction.get("bigg_id"))
        if rid is None or pathway.graph.nodes[rid]["kind"] != REACTION:
            continue
        seg = nx.Graph()
        towards = {}  # metabolite node -> whether its segment runs from it (True) or into it (False)
        for s in reaction["segments"].values():
            seg.add_edge(s["from_node_id"], s["to_node_id"])
            towards.setdefault(s["from_node_id"], True)
            towards.setdefault(s["to_node_id"], False)
        mid = next((n for n in seg if nodes.get(n, {}).get("node_type") == "midmarker"), None)
        if mid is None:
            continue
        d = pathway.graph.nodes[rid]
        did = rid if rid not in g else f"{rid}@{key}"  # a reaction drawn more than once: clones
        marker = 2 * ESCHER_RADIUS["marker"]
        g.add_node(
            did,
            of=rid,
            kind=REACTION,
            label=d["label"],
            sbgn=d.get("sbgn"),
            width=d["width"],
            height=d["height"],
            own_shape="circle",
            own_width=marker,
            own_height=marker,
        )
        pos[did] = xy(nodes[mid])
        signs: dict[str, set[bool]] = {}  # metabolite -> {is product}; both for one on both sides
        for m in reaction.get("metabolites", []):
            signs.setdefault(m["bigg_id"], set()).add(m["coefficient"] > 0)
        for nid in seg:
            if nid not in drawn:
                continue
            path = nx.shortest_path(seg, nid, mid)
            inner = [xy(nodes[n]) for n in path[1:-1] if n in nodes]
            side = signs.get(nodes[nid]["bigg_id"], {False})
            # on both sides (A -> A, e.g. a modified protein under one id): its segment's direction says which
            product = (not towards.get(nid, True)) if len(side) > 1 else side == {True}
            if product:  # reaction -> metabolite
                g.add_edge(did, drawn[nid], arc=PRODUCTION)
                routes[(did, drawn[nid])] = inner[::-1]
            else:
                g.add_edge(drawn[nid], did, arc=CONSUMPTION)
                routes[(drawn[nid], did)] = inner
    return Drawing(graph=g, pos=pos, routes=routes)


def _tool_env(seed: int) -> dict[str, str]:
    """The environment a tool's Python runs in: ours, with Python's hash randomisation fixed by the seed
    (``PYTHONHASHSEED``). A tool that iterates over sets of strings (MetaCarto does) otherwise draws a different
    map in every process, whatever its own options."""
    return {**os.environ, "PYTHONHASHSEED": str(seed % 2**32)}


def _run_tool(
    name: str, args: list[str], out_glob: str, pathway: Pathway, seed: int = 0, out: Path | None = None
) -> Drawing:
    """Run a tool under ``.tools/<name>`` (its own ``.venv``) with an output folder, read the Escher map it
    writes (``out_glob`` inside that folder). ``seed`` fixes Python's hash randomisation (``_tool_env``). ``out``:
    the output folder, kept for a later run (default: a temporary one)."""
    if out is None:
        with tempfile.TemporaryDirectory() as tmp:
            return _run_tool(name, args, out_glob, pathway, seed, Path(tmp))
    tool = TOOLS_DIR / name
    python = _python(name)
    if pathway.source is None:
        raise RuntimeError(f"{name} needs the SBML file")
    model = str(Path(pathway.source).resolve())
    result = subprocess.run(
        [str(python), *[a.format(model=model, out=str(out)) for a in args]],
        cwd=tool,
        capture_output=True,
        text=True,
        check=False,
        env=_tool_env(seed),
    )
    maps = sorted(out.glob(out_glob))  # tools may exit non-zero on their own checks and still write it
    return _escher_file(pathway, maps[0] if maps else out / out_glob, result)


def metacarto(pathway: Pathway, seed: int) -> Drawing:
    """MetaCarto 2, the whole model on one canvas (``layout_v2.py --canvas-only``), with pFBA directions; for
    models where FBA cannot run (no objective, no flux bounds), without them (``--no-fba``). It has no seed of
    its own, but its map depends on the order of Python's sets: ``seed`` fixes that order (``_tool_env``)."""
    args = ["layout_v2.py", "--model", "{model}", "--canvas-only", "--out", "{out}", "--quiet"]
    try:
        return _run_tool("MetaCarto", args, "**/*_Canvas.json", pathway, seed)
    except RuntimeError:
        return _run_tool("MetaCarto", [*args, "--no-fba"], "**/*_Canvas.json", pathway, seed)


def sbml2map(pathway: Pathway, seed: int) -> Drawing:
    """sbml2map, structural map (no flux sampling), every eligible reaction."""
    args = [
        "sbml2map.py",
        "--model",
        "{model}",
        "--no-sampling",
        "--coverage",
        "100",
        "--seed",
        str(seed),
        "--output-dir",
        "{out}",
    ]
    return _run_tool("sbml2map", args, "escher_map.json", pathway, seed)


def small_pathway_layout(pathway: Pathway, seed: int) -> Drawing:
    """Anja Tietz's small-pathway-layout (``sbml_autolayout``) with its defaults: main metabolites and cofactors from
    the source's annotations, curated cycles and main paths; models of more than 150 reactions refused; modifiers,
    exchange reactions and protons not drawn. Read from its Escher map. Deterministic: ``seed`` is ignored."""
    args = ["-m", "sbml_autolayout", "{model}", "-o", "{out}/map"]
    return _run_tool("small-pathway-layout", args, "map.escher.json", pathway, seed)


def small_pathway_layout_extended(reduced: Pathway, full: Pathway, seed: int) -> tuple[Drawing, Drawing]:
    """small-pathway-layout's own way to build on a map (issue #18): the reduced model laid out, then the full model
    with ``--previous`` the first run's SBML, which keeps every position it has and places only what is new. Both
    runs in one folder; returns (reduced drawing, extended drawing)."""
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp)
        first = _run_tool(
            "small-pathway-layout",
            ["-m", "sbml_autolayout", "{model}", "-o", "{out}/reduced"],
            "reduced.escher.json",
            reduced,
            seed,
            out,
        )
        second = _run_tool(
            "small-pathway-layout",
            ["-m", "sbml_autolayout", "{model}", "-o", "{out}/full", "--previous", "{out}/reduced.sbml"],
            "full.escher.json",
            full,
            seed,
            out,
        )
    return first, second


def _python(name: str) -> Path:
    python = TOOLS_DIR / name / ".venv" / "bin" / "python"
    if not python.exists():
        raise RuntimeError(f"{name} is not set up in {TOOLS_DIR / name} (see the README)")
    return python


def _escher_file(pathway: Pathway, path: Path, result: subprocess.CompletedProcess) -> Drawing:
    if not path.exists():
        raise RuntimeError((result.stderr or result.stdout).strip()[-500:] or "no map written")
    drawing = escher_drawing(pathway, json.loads(path.read_text()))
    if not drawing.pos:
        raise RuntimeError("no node of the model found in the map")
    return drawing


def ecmapper(pathway: Pathway, seed: int, pack: bool = False) -> Drawing:
    """ecmapper's draft map: the model matched to the BRENDA map (``prepare``; with the subsystems from
    ``<model>.json`` next to the model, a BiGG JSON, where there is one), then the map (``run``): the subsystems
    arranged with few crossing links, or with ``pack`` packed without the links between them. Subsystems that
    ecmapper sets aside (drawn elsewhere already) go to a separate map, which isn't read."""
    python = _python("ecmapper")
    if pathway.source is None:
        raise RuntimeError("ecmapper needs the SBML file")
    model = Path(pathway.source).resolve()
    brenda = TOOLS_DIR / "ecmapper" / "BRENDAmap"
    with tempfile.TemporaryDirectory() as tmp:
        prep = Path(tmp) / "prep.pkl"
        args = ["-m", "ecmapper.draft_map.prepare", str(model), str(brenda / "BRENDA_map_reactions.json"), str(prep)]
        if model.with_suffix(".json").exists():
            args += ["--subsystems", str(model.with_suffix(".json"))]
        result = subprocess.run([str(python), *args], capture_output=True, text=True, check=False, env=_tool_env(seed))
        if not prep.exists():
            raise RuntimeError((result.stderr or result.stdout).strip()[-500:] or "prepare failed")
        out = Path(tmp) / "out"
        args = [
            "-m",
            "ecmapper.draft_map.run",
            str(prep),
            str(brenda / "BRENDA_map_reactions.json"),
            str(brenda / "BRENDA_map.svg"),
            str(out),
            "--seed",
            str(seed),
            *(["--pack"] if pack else []),
        ]
        result = subprocess.run([str(python), *args], capture_output=True, text=True, check=False, env=_tool_env(seed))
        return _escher_file(pathway, out / "draft_map.escher.json", result)


def ecmapper_packed(pathway: Pathway, seed: int) -> Drawing:
    return ecmapper(pathway, seed, pack=True)


def rules_layout(pathway: Pathway, seed: int) -> Drawing:
    """sbml_pathway_layout.py, the whole model in one drawing (``--max-cluster`` above any model's size; by default
    models of more than 60 reactions are split into several drawings), read from its Escher map; drawings that break
    its rules too (``--write-failing``, its PR #3). Deterministic: ``seed`` is ignored."""
    python = _python("automatic_layout_following_our_rules")
    if pathway.source is None:
        raise RuntimeError("automatic_layout_following_our_rules needs the SBML file")
    with tempfile.TemporaryDirectory() as tmp:
        args = [
            str(TOOLS_DIR / "automatic_layout_following_our_rules" / "sbml_pathway_layout.py"),
            str(Path(pathway.source).resolve()),
            "--out",
            str(Path(tmp) / "model"),
            "--max-cluster",
            "1000000",
            "--escher",
            "--no-sbml-layout",
            "--write-failing",  # drawings that break its rules too, to show what failed (exit code 1, map written)
        ]
        result = subprocess.run(
            [str(python), *args], capture_output=True, text=True, check=False, cwd=tmp, env=_tool_env(seed)
        )
        return _escher_file(pathway, Path(tmp) / "model.escher.json", result)


def open_meta_maps(pathway: Pathway, seed: int, out: Path | None = None, previous: Path | None = None) -> Drawing:
    """Open Meta Maps Composer (``project.py compose``): Atlas match + Bézier completion, written as an Escher map.

    Clone or symlink under ``.tools/Open-Meta-Maps``. The pipeline pins ``PYTHONHASHSEED=0`` in its job process;
    ``seed`` still fixes the parent tool env via ``_tool_env``. Needs the Atlas DB, Node layout backend and libavoid
    routers (see Open-Meta-Maps README / ``project.py setup``). ``out``: the output folder, kept for a later run
    (default: a temporary one); ``previous``: a previous result JSON to build on (its ``--previous``, issue #18)."""
    if out is None:
        with tempfile.TemporaryDirectory() as tmp:
            return open_meta_maps(pathway, seed, Path(tmp), previous)
    python = _python("Open-Meta-Maps")
    tool = TOOLS_DIR / "Open-Meta-Maps"
    if pathway.source is None:
        raise RuntimeError("open-meta-maps needs the SBML file")
    model = str(Path(pathway.source).resolve())
    args = [str(python), "project.py", "compose", "--gem", model, "--out", str(out), "--source-paths"]
    result = subprocess.run(
        [*args, *(["--previous", str(previous)] if previous else [])],
        cwd=tool,
        capture_output=True,
        text=True,
        check=False,
        env=_tool_env(seed),
    )
    drawing = _escher_file(pathway, _omm_result(out), result)
    provenance = out / "reaction_provenance.json"
    if provenance.exists():
        drawing.info.update(map_reuse(json.loads(provenance.read_text())))
    return drawing


def _omm_result(out: Path) -> Path:
    maps = sorted(out.glob("OpenMetaMaps_*_result.json"))
    return maps[0] if maps else out / "OpenMetaMaps_result.json"


def open_meta_maps_extended(reduced: Pathway, full: Pathway, seed: int) -> tuple[Drawing, Drawing]:
    """Open Meta Maps' own way to build on a map (issue #18): the reduced model composed, then the full model with
    ``--previous`` the first result JSON (matched nodes pinned, new reactions grafted). Returns (reduced drawing,
    extended drawing)."""
    with tempfile.TemporaryDirectory() as tmp:
        first = open_meta_maps(reduced, seed, Path(tmp) / "reduced")
        second = open_meta_maps(full, seed, Path(tmp) / "full", previous=_omm_result(Path(tmp) / "reduced"))
    return first, second


def map_reuse(provenance: list[dict]) -> dict[str, object]:
    """From Open Meta Maps' ``reaction_provenance.json`` (one entry per reaction): the share of reactions whose
    layout comes from a curated map of its Atlas (``layout_provenance`` expert_exact, expert_topological,
    expert_adapted; ``de_novo``: laid out by the tool), and those reactions by the kind of map they come from
    (``transfer.source_kind``: escher, metabolismregulation, brenda, reactome, ...)."""
    if not provenance:
        return {}
    reused = [p for p in provenance if str(p.get("layout_provenance", "")).startswith("expert")]
    kinds: dict[str, int] = {}
    for p in reused:
        kind = (p.get("transfer") or {}).get("source_kind") or "unknown"
        kinds[kind] = kinds.get(kind, 0) + 1
    return {
        "reused_share": round(len(reused) / len(provenance), 4),
        "reused_sources": ", ".join(f"{k} {n}" for k, n in sorted(kinds.items(), key=lambda kv: (-kv[1], kv[0]))),
    }
