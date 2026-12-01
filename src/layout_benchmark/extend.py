"""Building on a previous layout (issue #18): a model with some reactions removed is laid out, then extended to the
full model, and the nodes both drawings have are compared: how far they moved, in the tools' own coordinates.

Reduced models are made from the benchmark's own models, in two scenarios:

- ``tail``: a connected piece at one end of the map, closest to "the map grew";
- ``random``: reactions picked at random.

Both are reproducible from the seed.
"""

import dataclasses
import math
import random
import shutil
import tempfile
from collections import deque
from collections.abc import Iterator
from pathlib import Path

import libsbml
import networkx as nx
import numpy as np
from scipy.spatial import procrustes

from .drawing import Drawing, Positions
from .external import open_meta_maps_extended, small_pathway_layout_extended
from .graph import REACTION, Pathway
from .manifest import ModelSpec
from .metrics import kept_in_place
from .reproducibility import shifts
from .rules import is_cofactor
from .runner import model_pathway, run_in_process, run_layout, spec_for

SCENARIOS = ("tail", "random")
# relayout: the full model again, same seed; native: the tool's own way to extend; warm: the library starts from the
# reduced drawing; pinned: the library keeps the reduced drawing's nodes where they are
MODES = ("relayout", "native", "warm", "pinned")
DEFAULT_MODES = ("relayout", "native")  # warm and pinned on request
MIN_REACTIONS = 5  # smaller models are too small to remove a share of
# the tools with a way of their own to extend a map: (reduced, full, seed) -> (reduced drawing, extended drawing)
NATIVE = {"small-pathway-layout": small_pathway_layout_extended, "open-meta-maps": open_meta_maps_extended}


def _builds_on(name: str, pin: bool):
    def run(pathway: Pathway, seed: int, start: Positions, old: set[str]) -> Positions:
        from .layouts import LAYOUTS

        return LAYOUTS[name](pathway, seed, previous=start, pinned=old if pin else ())

    return run


# (layout, mode) -> (full pathway, seed, start positions of every node, the reduced drawing's nodes) -> positions;
# pinned holds only the reduced drawing's nodes, the library places the new ones. Only where the library honours it (the spike
# in #18: fCoSE's fixedNodeConstraint, networkx's fixed, neato's pinned pos; as a start, only neato kept the drawing:
# fCoSE, cose-bilkent, cola, igraph and networkx moved as much as a new layout, and fdp didn't keep pins).
EXTENSIONS = {
    ("networkx-spring", "pinned"): _builds_on("networkx-spring", pin=True),
    ("graphviz-neato", "warm"): _builds_on("graphviz-neato", pin=False),
    ("graphviz-neato", "pinned"): _builds_on("graphviz-neato", pin=True),
    ("cytoscape-fcose", "pinned"): _builds_on("cytoscape-fcose", pin=True),
}
COLUMNS = [
    "model",
    "layout",
    "scenario",
    "mode",
    "fraction",
    "seed",
    "reactions",
    "removed",
    "max_shift",
    "median_shift",
    "kept_share",
    "kept_share_aligned",
    "procrustes",
    "nodes_compared",
    "nodes_new",
    "nodes_lost",
    "score",
    "hard_passed",
    "seconds_reduced",
    "seconds_extended",
    "error",
]
START_OFFSET = 0.05  # a new node's start: within this share of the previous drawing's diagonal of its anchor
LINKING_MAX_REACTIONS = 4  # a species in more reactions (a hub) doesn't link them for ``tail``; nor a listed cofactor


def reactions_to_remove(pathway: Pathway, scenario: str, fraction: float, seed: int) -> list[str]:
    """The reactions a reduced model leaves out: ``max(1, round(fraction * reactions))`` of them, picked by
    ``scenario`` (``SCENARIOS``) with ``seed``."""
    if scenario not in SCENARIOS:
        raise ValueError(f"unknown scenario {scenario!r}: one of {', '.join(SCENARIOS)}")
    reactions = sorted(n for n, d in pathway.graph.nodes(data=True) if d["kind"] == REACTION)
    target = min(max(1, round(fraction * len(reactions))), max(1, len(reactions) - 1))  # one stays at least
    rng = random.Random(seed)
    if scenario == "random":
        return rng.sample(reactions, target)
    return _tail(_reaction_graph(pathway, reactions), target, rng)


def _reaction_graph(pathway: Pathway, reactions: list[str]) -> nx.Graph:
    """Reactions linked when they share a species that takes part in at most ``LINKING_MAX_REACTIONS`` reactions and
    is not one of the project's cofactors (``rules.is_cofactor``, as the cycles rule leaves them out)."""
    g = pathway.graph
    by_species: dict[str, set[str]] = {}
    for r in reactions:
        for s in set(g.predecessors(r)) | set(g.successors(r)):
            if not is_cofactor(g.nodes[s], s):
                by_species.setdefault(s, set()).add(r)
    links = nx.Graph()
    links.add_nodes_from(reactions)
    for rs in by_species.values():
        if len(rs) <= LINKING_MAX_REACTIONS:
            members = sorted(rs)
            links.add_edges_from((a, b) for i, a in enumerate(members) for b in members[i + 1 :])
    return links


def _tail(links: nx.Graph, target: int, rng: random.Random) -> list[str]:
    """``target`` reactions from one end of the map: a breadth-first search from one of the farthest reactions of the
    largest part (``rng`` picks among equally far ones); when that part runs out, the next largest part."""
    taken: list[str] = []
    left = links.copy()
    while len(taken) < target:
        part = left.subgraph(min(nx.connected_components(left), key=lambda c: (-len(c), min(c))))
        eccentricity = nx.eccentricity(part)
        farthest = max(eccentricity.values())
        start = rng.choice(sorted(n for n, e in eccentricity.items() if e == farthest))
        seen, queue = {start}, deque([start])
        while queue and len(taken) < target:
            node = queue.popleft()
            taken.append(node)
            for nb in sorted(part.neighbors(node)):
                if nb not in seen:
                    seen.add(nb)
                    queue.append(nb)
        left.remove_nodes_from(seen & set(taken))
    return taken


def write_reduced(source: Path, remove: set[str], out: Path) -> Path:
    """The SBML model at ``source`` without the reactions in ``remove`` and the species no longer in any reaction,
    written to ``out``. Ids are kept. What pointed at a removed element goes too: flux objectives (FBC) and group
    members (subsystems), so the file stays consistent for tools that read it with an FBA library. The SBML Layout
    package is turned off: the model's own layout would keep glyphs of what was removed. A companion
    ``<stem>.json`` (a BiGG JSON, which ecmapper reads for subsystems) is copied next to ``out``, so the reduced
    model is laid out with the same inputs as the full one."""
    doc = libsbml.readSBMLFromFile(str(source))
    model = doc.getModel()
    missing = [rid for rid in sorted(remove) if model.removeReaction(rid) is None]
    if missing:  # an SBML-qual transition or an unknown id: the row would report a reaction removed that was not
        raise ValueError(f"not SBML reactions, cannot remove: {', '.join(missing)}")
    used = set()
    for r in model.getListOfReactions():
        for refs in (r.getListOfReactants(), r.getListOfProducts(), r.getListOfModifiers()):
            used.update(ref.getSpecies() for ref in refs)
    orphans = sorted(s.getId() for s in model.getListOfSpecies() if s.getId() not in used)
    for sid in orphans:
        model.removeSpecies(sid)
    _drop_references(model, set(remove) | set(orphans))
    plugin = model.getPlugin("layout")
    if plugin is not None:
        doc.enablePackage(plugin.getURI(), "layout", False)
    out.parent.mkdir(parents=True, exist_ok=True)
    if not libsbml.writeSBMLToFile(doc, str(out)):
        raise RuntimeError(f"could not write {out}")
    if source.with_suffix(".json").exists():
        shutil.copyfile(source.with_suffix(".json"), out.with_suffix(".json"))
    return out


def _drop_references(model: libsbml.Model, removed: set[str]) -> None:
    """Flux objectives (FBC) and group members (Groups) that point at a removed reaction or species."""
    fbc = model.getPlugin("fbc")
    for objective in fbc.getListOfObjectives() if fbc is not None else []:
        fluxes = objective.getListOfFluxObjectives()
        for i in reversed(range(fluxes.size())):
            if fluxes.get(i).getReaction() in removed:
                fluxes.remove(i)
    groups = model.getPlugin("groups")
    for group in groups.getListOfGroups() if groups is not None else []:
        members = group.getListOfMembers()
        for i in reversed(range(members.size())):
            if members.get(i).getIdRef() in removed:
                members.remove(i)


def matched_positions(first: Drawing, second: Drawing) -> tuple[dict, dict]:
    """The positions of two drawings of (versions of) one model, keyed so that the same drawn element has the same key
    in both. Drawn ids don't do: Escher tools number a map's nodes (``S2@3``) and an extended map renumbers them. A
    model node drawn once in both drawings is keyed by its model id; one drawn more than once in either (clones) by
    its model id and the model ids of the nodes it is linked to (a cofactor's clone per reaction). Keys that two
    drawn nodes of one drawing share are ambiguous and left out."""

    def keyed(drawing: Drawing, cloned: set[str]) -> dict:
        g, out, seen = drawing.graph, {}, set()
        for node, xy in drawing.pos.items():
            of = g.nodes[node].get("of", node) if node in g else node
            if of in cloned:
                linked = {g.nodes[n].get("of", n) for n in (*g.predecessors(node), *g.successors(node))}
                key = (of, tuple(sorted(linked)))
            else:
                key = (of,)
            if key in out or key in seen:
                out.pop(key, None)
                seen.add(key)
            else:
                out[key] = xy
        return out

    def counts(drawing: Drawing) -> dict[str, int]:
        c: dict[str, int] = {}
        for node in drawing.pos:
            of = drawing.graph.nodes[node].get("of", node) if node in drawing.graph else node
            c[of] = c.get(of, 0) + 1
        return c

    a, b = counts(first), counts(second)
    cloned = {of for of in a.keys() | b.keys() if a.get(of, 0) > 1 or b.get(of, 0) > 1}
    return keyed(first, cloned), keyed(second, cloned)


def compare_extension(reduced: Positions, extended: Positions) -> dict[str, object]:
    """How a drawing of the reduced model and its extension to the full model compare, on the drawn nodes both have
    (``shifts``, as the reproducibility check measures them): ``max_shift`` and ``median_shift`` (fractions of the
    larger drawing's diagonal), ``kept_share`` (shared nodes kept in place: ``metrics.kept_in_place`` without
    alignment, within ``metrics.KEPT_TOLERANCE`` of the reduced drawing's diagonal, the benchmark's one definition;
    ``kept_share_aligned``: the same after one uniform scale and translation, for a map kept but moved as a whole),
    ``procrustes`` (what remains after the best alignment: whether the shared part kept its shape, even if moved),
    and how many drawn nodes are shared, only in the extension (``nodes_new``) or only in the reduced drawing
    (``nodes_lost``). The shift columns are None with fewer than three shared nodes."""
    nodes, a, b, shift = shifts(reduced, extended)
    result: dict[str, object] = {
        "max_shift": None,
        "median_shift": None,
        "kept_share": None,
        "kept_share_aligned": None,
        "procrustes": None,
        "nodes_compared": len(nodes),
        "nodes_new": len(set(extended) - set(reduced)),
        "nodes_lost": len(set(reduced) - set(extended)),
    }
    if shift is None:
        return result
    result.update(
        max_shift=float(shift.max()),
        median_shift=float(np.median(shift)),
        kept_share=kept_in_place(reduced, extended)["kept_share"],
        kept_share_aligned=kept_in_place(reduced, extended, align=True)["kept_share"],
    )
    try:
        result["procrustes"] = float(procrustes(a, b)[2])
    except ValueError:  # one drawing puts every shared node at one point
        pass
    return result


def _score(drawing: Drawing, pathway: Pathway, layout: str) -> tuple[float | None, str]:
    """The pathway layout scorer's combined score of a drawing and its hard rules passed ("passed/applying")."""
    from .metrics import all_metrics
    from .scorer import evaluate

    s = evaluate(all_metrics(drawing, pathway, layout=layout))
    return s["overall"], f"{s['hard_pass']}/{s['hard_total']}"


def check(
    models: list[Path | ModelSpec],
    layouts: list[str],
    seed: int = 0,
    timeout: float = 300.0,
    names: dict[Path, str] | None = None,
    fraction: float = 0.2,
    scenarios: tuple[str, ...] = SCENARIOS,
    modes: tuple[str, ...] = DEFAULT_MODES,
) -> Iterator[dict]:
    """One row (``COLUMNS``) per model, layout, scenario and mode: the reduced model (``reactions_to_remove``) laid
    out, then the full one (``relayout``: laid out again with the same seed, every layout; ``native``: the tool's own
    way, only the layouts in ``NATIVE``), and the two drawings compared (``compare_extension``), with the extended
    drawing's score. Each run in its own process with ``timeout``; a failure is the row's ``error``. Models with
    fewer than ``MIN_REACTIONS`` reactions get rows with the error "too small"."""
    for item in models:
        spec = item if isinstance(item, ModelSpec) else spec_for(item)
        model = (names or {}).get(spec.path, spec.name or spec.path.stem)
        runs = [(name, mode) for name in layouts for mode in modes if _applies(name, mode)]
        try:
            full = model_pathway(spec, model)
        except Exception as ex:  # noqa: BLE001 -- the model's rows carry the error; the other models still run
            yield from _error_rows(model, fraction, seed, None, scenarios, runs, f"model: {_error(ex)}")
            continue
        base = {"model": model, "fraction": fraction, "seed": seed, "reactions": len(full.reactions)}
        full_runs: dict[str, tuple] = {}  # relayout: the full model's drawing per layout, shared by the scenarios
        with tempfile.TemporaryDirectory() as tmp:
            for scenario in scenarios:
                reduced, removed = None, None
                reduced_runs: dict[str, tuple] = {}  # the reduced drawing per layout, shared by the modes
                if len(full.reactions) >= MIN_REACTIONS:
                    try:
                        remove = reactions_to_remove(full, scenario, fraction, seed)
                        path = write_reduced(spec.path, set(remove), Path(tmp) / scenario / spec.path.name)
                        reduced, removed = model_pathway(dataclasses.replace(spec, path=path), model), len(remove)
                    except Exception as ex:  # noqa: BLE001 -- this scenario's rows carry the error
                        problem = f"reduce: {_error(ex)}"
                        yield from _error_rows(model, fraction, seed, len(full.reactions), [scenario], runs, problem)
                        continue
                for name, mode in runs:
                    row = dict.fromkeys(COLUMNS)
                    row.update(base, layout=name, scenario=scenario, mode=mode, removed=removed)
                    if reduced is None:
                        row["error"] = "too small"
                        yield row
                    else:
                        yield _extend_row(row, name, mode, reduced, full, seed, timeout, full_runs, reduced_runs)


def _error(ex: Exception) -> str:
    return f"{type(ex).__name__}: {ex}"


def _error_rows(model, fraction, seed, reactions, scenarios, runs, error) -> Iterator[dict]:
    """A row per scenario, layout and mode with ``error``: a model that couldn't be read or reduced."""
    for scenario in scenarios:
        for name, mode in runs:
            row = dict.fromkeys(COLUMNS)
            row.update(
                model=model,
                fraction=fraction,
                seed=seed,
                reactions=reactions,
                layout=name,
                scenario=scenario,
                mode=mode,
                error=error,
            )
            yield row


def _applies(name: str, mode: str) -> bool:
    if mode == "relayout":
        return True
    if mode == "native":
        return name in NATIVE
    return (name, mode) in EXTENSIONS


def _extended(name: str, mode: str, full: Pathway, seed: int, previous: Positions) -> Drawing:
    """The full model laid out building on ``previous`` (a warm or pinned mode, ``EXTENSIONS``): every node starts
    at ``start_positions``; pinned holds the nodes ``previous`` has, and the library places the new ones."""
    old = set(previous) & set(full.graph)
    return Drawing.of(full, EXTENSIONS[(name, mode)](full, seed, start_positions(full, previous, seed), old))


def _extend_row(row, name, mode, reduced, full, seed, timeout, full_runs, reduced_runs) -> dict:
    if mode == "native":
        pair, seconds, error = run_in_process(NATIVE[name], (reduced, full, seed), timeout)
        row["seconds_extended"] = round(seconds, 3)
        if error or pair is None:
            row["error"] = error or "no drawing"
            return row
        first, second = pair
    else:
        if name not in reduced_runs:
            reduced_runs[name] = run_layout(name, reduced, seed=seed, timeout=timeout)
        first, seconds, error = reduced_runs[name]
        row["seconds_reduced"] = round(seconds, 3)
        if error or first is None:
            row["error"] = error or "no drawing"
            return row
        if mode in ("warm", "pinned"):
            second, seconds, error = run_in_process(_extended, (name, mode, full, seed, first.pos), timeout)
        else:
            if name not in full_runs:
                full_runs[name] = run_layout(name, full, seed=seed, timeout=timeout)
            second, seconds, error = full_runs[name]
        row["seconds_extended"] = round(seconds, 3)
        if error or second is None:
            row["error"] = error or "no drawing"
            return row
    row.update(compare_extension(*matched_positions(first, second)))
    scored, _, error = run_in_process(_score, (second, full, name), timeout)
    if error or scored is None:
        row["error"] = f"score: {error or 'none'}"
    else:
        row["score"], row["hard_passed"] = scored
    return row


def start_positions(pathway: Pathway, previous: Positions, seed: int) -> Positions:
    """Where every node of the full model starts when a layout builds on the reduced drawing (``warm``, ``pinned``):
    a node of ``previous`` where it was; a new node next to its placed neighbours (their mean), in waves, so a new
    piece grows outward from where it attaches; a new part linked to nothing placed, near ``previous``' centroid.
    Each new node is offset from its anchor by up to ``START_OFFSET`` of the diagonal, drawn from the seed."""
    start = dict(previous)
    xs, ys = [p[0] for p in previous.values()], [p[1] for p in previous.values()]
    # a previous drawing with no extent (one node, all at one point): a unit radius, so new nodes still spread
    radius = (START_OFFSET * math.hypot(max(xs) - min(xs), max(ys) - min(ys)) if previous else 0.0) or 1.0
    centroid = (sum(xs) / len(xs), sum(ys) / len(ys)) if previous else (0.0, 0.0)
    rng = random.Random(seed)
    g = pathway.graph

    def near(anchor):
        angle, r = rng.uniform(0, 2 * math.pi), rng.uniform(0, radius)
        return (anchor[0] + r * math.cos(angle), anchor[1] + r * math.sin(angle))

    while left := sorted(n for n in g if n not in start):
        wave = {}
        for n in left:
            placed = [start[m] for m in (*g.predecessors(n), *g.successors(n)) if m in start]
            if placed:
                wave[n] = near((sum(x for x, _ in placed) / len(placed), sum(y for _, y in placed) / len(placed)))
        if not wave:  # a part with no link to anything placed
            wave = {n: near(centroid) for n in left}
        start.update(wave)
    return start
