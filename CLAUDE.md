# CLAUDE.md

Guidance for Claude Code in this repository.

## What this is

**layout-benchmark**: a benchmark of automatic layout algorithms for pathway maps in SBML, from BioHackathon Europe
2026, project 22 (*Open Pathway Maps*). Every model is laid out with many algorithms (40), drawn the same way, and
shown side by side with its reference layout where it has one. The report is published at
<https://elixir2026-project22.github.io/layout-benchmark/>. `README.md` is the user documentation: keep it in step
with changes (layouts, options, output).

## Code (`src/layout_benchmark/`)

- `graph.py`: an SBML model as a graph (`Pathway`): species and reactions as nodes, one edge per participant;
  SBGN class per species (from SBO terms), SBGN arc per edge, fixed node sizes per class.
- `layouts.py`: Graphviz, igraph, networkx, cytoscape.js, graphology and Reagraph adapters and the registry: `REGISTRY`, one `LayoutSpec`
  per layout (name, function, group, documentation link, `sizes` for the overlap metrics, `tool` under `.tools/`),
  in the expected order (also the report's order); `LAYOUTS`, `GROUP`, `LINKS`, `expected_rank` are derived from
  it. `js/layout.mjs` runs the cytoscape.js layouts headless in Node, `js/graph.mjs` graphology's (Sigma.js) and
  Reagraph's.
- `external.py`: MetaCarto, sbml2map, ecmapper (`ecmapper-brenda`, `-packed`), automatic_layout_following_our_rules
  (`proj22-rules`), small-pathway-layout and Open Meta Maps (`open-meta-maps`); all write Escher maps, read back as
  drawings (clones of metabolites and reactions, routes kept). `sbmlnet.py` + `sbmlnetwork_helper.py`: SBMLNetwork's
  auto layout and its reader for SBML Layout; the helper runs in SBMLNetwork's own environment.
- `versions.py`: each layout's tool and package versions (`LayoutSpec.tool` and `.packages`), recorded by `run`
  in `tool_version`; `versions OUT` fills rows made before (only while the tools are still at those versions). A
  `.tools/` folder that is no clone of its own (SBMLNetwork) gets its pip version, never the benchmark's commit.
- `drawing.py`: `Drawing`, what a tool draws (clones, routes, compartment boxes), its JSON, and the common scale.
- `reference.py`: reference layouts (`reference_drawing`: SBGN maps, matching SBML ids to glyphs, compartment
  glyphs; Escher maps; SBML Layout).
- `render.py`: the one SVG renderer. `report.py`: the HTML page (pictures, a score table per model) and
  `summary.html` (median rank per layout and metric; the columns come from `metrics.METRICS`);
  `report_extend.py`: the extension check's tables in both. `runner.py`: runs
  and results.
- `manifest.py` + `benchmark.yaml`: the benchmark's sets of models, with where each comes from (URLs, GitHub globs,
  local files), references, links and credits; the cache paths (`<data>/<set>/<name>`) and the lock file.
- `metrics.py`: gdMetriX's general metrics plus our pathway-specific ones, on the drawing as shown (`score`,
  `run --metrics`); `METRICS`: one `Metric` per column (label, group, direction, what it measures, source, how it is
  calculated), `SOURCES`: where metrics come from (shown in the report's headers and summary). `rules.py`: the
  project's layout rules (`rule_*` columns), called from `all_metrics`. `scorer.py`: the pathway layout scorer's
  combined score (core.js's thresholds and weights at c1f2ef7, as data) from the `rule_*` values and the
  reproducibility check; computed in the report (`report._scorer`), not stored in `results.csv`.
- `reproducibility.py`: the same model and seed laid out twice and compared (`compare_runs`: exact, congruent, differs;
  `check`: one row per model and layout; `across_seeds`: each layout once per seed, compared with the first seed's
  drawing, `SEED_COLUMNS`); the `reproducibility` command writes its own table (`--seeds` for the second). `--against OUT`: a
  run's saved drawings are the first runs (one more run each). Models are read as `run` reads them
  (`runner.model_pathway`: models with an SBGN reference get its SBGN classes and labels, which set node sizes). Two runs, not one
  drawing, so it is not in `metrics.METRICS`.
- `extend.py`: building on a previous layout (#18): a reduced model (`reactions_to_remove`: `tail`, a connected piece
  at one end, over reactions sharing a species in at most 4 reactions and not on the cofactor list,
  `rules.is_cofactor`; `random`; `write_reduced`: the SBML without them, flux objectives and group members pointing
  at them dropped, Layout package off, a companion `<stem>.json` copied for ecmapper), laid out, then extended
  (`relayout`: the full model again, same seed; `native`: `NATIVE`, the `--previous` of small-pathway-layout and of
  Open Meta Maps via `external.*_extended`), matched by model node (`matched_positions`: Escher drawn ids carry the map's node numbers, which an extended map
  renumbers; clones keyed by their links), compared with `compare_extension` (the shifts are
  `reproducibility.shifts`, shared with `compare_runs`; `kept_share` is `metrics.kept_in_place` without alignment).
  The `extend` command writes its own table (`COLUMNS`); runs go through `runner.run_in_process`. The report shows
  it where `OUT/extend.csv` exists (`report_extend.py`). `warm`/`pinned` (`EXTENSIONS`, agreed in #18 as separate rows): the full model laid out from `start_positions`
  (the reduced drawing, new nodes in waves next to their placed neighbours), through the adapters' keyword-only
  `previous`/`pin` (their default run is unchanged): networkx spring `fixed=`, Graphviz `pos` / `pos!` with
  `inputscale=72` (input in inches otherwise), cytoscape positions sent y-down and fCoSE's `fixedNodeConstraint`.
  Only those: in the spike, fCoSE, cose-bilkent, cola, igraph and networkx as a start moved as much as a new layout,
  `lock()` is ignored headless, and fdp doesn't keep pins. neato translates its output: read `kept_share_aligned`.
- `datasets.py`: `fetch` (downloads a manifest's files, GitHub with a token for private repositories) and
  `escher_to_sbml` (models from Escher maps that come without one: the IMD maps).
- `scripts/gallery_manifest.py`: writes the gallery's entries of `benchmark.yaml` (one-off, run when it changes).

## Environment and commands

- `uv sync --extra tests`; `(cd src/layout_benchmark/js && npm ci)`; `uv run pytest` (unit tests need no external
  tools; the tools' layouts are skipped in the per-layout test).
- External tools live in `.tools/` (untracked), each in its own uv environment: MetaCarto (v2.0.0), sbml2map, ecmapper,
  automatic_layout_following_our_rules, small-pathway-layout, Open-Meta-Maps (`project.py setup`: Atlas DB, Node,
  libavoid), SBMLNetwork (0.5.12, needs IPython and Skia). Setup commands are in the README. Without a tool, its
  layout reports an error.
- Graphviz from the system (`pygraphviz`). Distribution builds may lack GTS: the force-directed programs use
  `overlap=scale`, and sfdp prints "not built with triangulation library" but still returns a layout.
- Data: `uv run layout-benchmark fetch benchmark.yaml` caches every model in `data/<set>/` and writes
  `data/manifest.lock.json` (commits, expanded globs, each cached file's source URL: a changed source is
  downloaded again, and `run`/`reproducibility` refuse a stale cache, `datasets.stale`); after that no command
  needs the network. data_shared is
  private: `fetch` uses `GITHUB_TOKEN` or `gh auth token`.
- The full cycle:
  1. `uv run layout-benchmark run benchmark.yaml -o results/all` (hours on the big models). For part of a run:
     `run benchmark.yaml -o results/all --append --only <names> [--layouts a,b]`, which replaces only those
     models' (or layouts') rows.
  2. `uv run layout-benchmark render results/all --manifest benchmark.yaml`: redraws every picture and the page from
     the saved positions in seconds, without rerunning layouts.
     `uv run layout-benchmark score results/all --manifest benchmark.yaml`: the metrics, from the saved drawings,
     into `results.csv` (`--only`, `--layouts` for part; `--jobs N` drawings at once; each drawing in its own
     process with `--timeout`, 600 s; failures in `metrics_error`). Each gdMetriX metric is computed on its own:
     one that fails is left empty and named in `metrics_error`, the drawing keeps the others (#50; homogeneity is
     empty for nodes on one line).
  3. `uv run layout-benchmark publish results/all results/site --name all`: a copy without local paths.
  4. Publish: `results/site` copied over a worktree of the `gh-pages` branch and committed as a normal commit (a
     force-push that would replace the branch's history is refused); only on the user's go-ahead. Leave `api/`
     there as it is: the API docs, published by `.github/workflows/docs.yml` on every push to main (#39).
- `results.csv` is written after every model, so a stopped run keeps everything that finished. Each command
  reads it once (`runner.read_results`) and rewrites it whole (`runner.write_results`: a temporary file, then put in
  its place, so a stop while writing leaves the previous table), so only one command per OUT folder at a time
  (`locked`, `OUT/.lock`; ad hoc scripts must not call `_apply_manifest` on a partial set of rows: it writes them
  back; `_with_manifest` only updates the rows). CI runs ruff (pinned, as the pre-commit config) and pytest. `run --append --layouts X`
  keeps the reference rows and their scores.

## How to add

Step by step, for a layout, a model or a metric: [`CONTRIBUTING.md`](CONTRIBUTING.md). Keep it in step with the
code and the decisions below.

## Decisions (from the project lead)

- **No layout is removed for failing or misbehaving** (errors, timeouts, refusals, runs that aren't reproducible,
  as graphviz-fdp's): the benchmark tests every layout, including ones we wouldn't recommend; failures are results,
  shown in the report. Recommendations come from the results, not from dropping layouts (user, 2026-11-12).
- **Keep layouts as close to the tools' output as possible.** The JSON keeps each tool's own coordinates; pictures
  use one uniform scale (nearest neighbours 1.5 species widths apart: the median width of the drawn species, clones
  at their drawn size, reactions left out), which changes no shape. Scaling to each tool's own node sizes was tried
  and dropped (user, 2026-11-11): each tool's sizes mean something else (label boxes, glyphs, Escher circles with
  labels beside them), and it needed an exception per tool. No edge routing of our own: edges are straight, except
  routes a tool returns itself (Escher maps).
- **Node sizes are fixed per SBGN class, never sized to the label**; long labels are cut with "…".
- **One SVG renderer for every picture**: SBGN shapes and arcs, SBGN clone markers, species coloured by compartment
  (with a legend). SBMLNetwork is used as a layout and a reader only: drawing with it needed too many workarounds.
- **Compartment boxes only where they are real**: in references, cytoscape.js's compound layouts
  (`*-compartments`) and SBMLNetwork (its compartment glyphs). Never derived by us. The Escher tools draw none.
- **The manifest is the one place for inputs**: where each model comes from, its reference, links (shown in the
  report, GitHub files at their commit) and credits. No side files, no links derived from local checkouts.
- **References are data, not runs**: `render` rebuilds them from their files. SBGN maps are matched by the gallery's old
  id scheme (`s_n0` is glyph `n0`), else by name (MINERVA exports); `reference: layout` in the manifest uses a
  model's own SBML Layout (the gallery's official SBML downloads since #32, the Reactome pathway); `"{stem}.escher.json"` an Escher map (the IMD maps, whose model
  is made from the map itself); `reference_kind: brenda-map` the BRENDA pathways' place on BRENDA's map
  (`brenda_map_drawing`, from ecmapper's `BRENDAmap/BRENDA_map_reactions.json`, one file for the set: the subsystem
  sharing the most BRENDA reaction ids; reactions by id then EC, metabolites by `_name_key`, then the one left
  over per reaction; directions from the model, as the map's main links have arrows at both ends).
- **Metrics**: the general graph-drawing metrics come from gdMetriX (imported, not copied; GPL-3.0), checked against
  GraphDrawingBenchmark's published values (961 of 1,000 crossing counts equal, the rest off by one: a different
  definition). Don't reimplement what gdMetriX has. Decided with the user (2026-11-11), metric by metric:
  - on **the drawing as shown**, in the tool's own coordinates: clones are nodes, left-out nodes absent, routes as
    the polylines drawn (`segment_graph`; pieces shared by several edges once); `coverage` says how much is drawn;
  - **overlaps with each tool's own node sizes** (`own_sizes`: the sizes Graphviz/cytoscape.js are given, Escher's
    circles r 20/10/5, SBMLNetwork's and SBGN glyphs saved as `own_width`/`own_height`); none for igraph/networkx.
    Our common scale must not decide a metric (it's only for pictures);
  - **compartments only where the tool draws boxes**; the hull-based measure was dropped (nested compartments
    counted as wrong);
  - stress dropped for now (a sum over pairs, not comparable between models); area per node left out (it would
    depend on our scale).
  - **the scorer's combined score** (`scorer.py`, user 2026-11-13, issue #26): the scorer's thresholds and weights
    re-implemented in Python, pinned to core.js c1f2ef7 (cross-checked: equal to core.js's `evaluate()` on all 1,785
    drawings of the full run); JavaScript rounding (halves up). Summary: median over the models a layout drew,
    failed runs left out (the "laid out" column shows them). The raw values and ranks stay next to it.
  - **the project's layout rules** (`rules.py`, user 2026-11-12): raw values only (no thresholds, scores or
    overall), written from the definitions of the scorer's `core.js` and `svg_layout_metrics.py` (no code copied:
    neither has a licence). Where they differ: the shared definition; else the one measuring the layout itself (not
    the file format, not what else a tool draws, not a computing limit); else core.js's. So: lines
    through species only (not reactions); cycles without cofactors (scorer's names) and Escher secondary nodes,
    put in one form and order before picking (networkx's order depends on the hash seed, ties went to the first);
    aspect/density on the drawn nodes' extent (no compartment boxes); bends = turns over 25 degrees. Each `how`
    says which. "Line through a node" uses the exact shape (`THROUGH_SHRINK` 0; the tools shrink by 2 px). Labels:
    not applicable (our renderer). Checked against core.js on the IMD Escher maps: through-nodes, cofactor hubs,
    cycles and placement equal; crossings, aspect, density close; bends and longest line differ by definition.
  - **one "pathway maps" band** (user 2026-11-12): `METRICS` ordered by the project's rules (hard: cycles,
    cofactors, crossing, through, placement, aspect; soft: long lines, bends, density, overlaps), then our own
    checks (drawn, compartments); each column keeps its source (project rule or this package). Placement keeps
    both `rule_opposite_share` and our `participant_consistency` (it sees routed corners). Bands and groups are
    spans: keep each contiguous (tested).
- **Licences**: code MIT. Gallery maps CC BY 4.0 (credited per model in the report). BRENDA (its pathway map
  included) CC BY 4.0. Reactome (reactome.org/license, read 2026-11-13): data CC0, pathway diagrams CC BY 4.0 with
  credit, a link to the licence and modifications marked (our reference is its diagram, redrawn). The Stress Knowledge Map (PSS)
  data CC BY-NC 4.0. IMD maps: Jadzia Murphy's, mostly unpublished, for the VMH (2026-11-12, Slack): only the
  "Amino Acid Metabolism Disorders" folder, Glycolysis, Pentose Metabolism and Pyruvate metabolism and the Krebs
  cycle (11 maps, online in the VMH; not Beta Oxidation) may be run and shown, credit "shown with permission, not
  for reuse"; VMH states no licence for its maps. The other 33 maps were removed from the
  benchmark and its results. BiGG Models (e_coli_core, iML1515): © 2019 UC
  Regents, educational, research and non-profit use, the notice with every copy. iCH360: MIT (its repository;
  which copy data_shared holds is unconfirmed). Mycoplasma: The SEED 2013 (site gone), licence not stated (Sébastien
  Moretti). A model's own `credit`/`licence` in the manifest win over its set's.

## Tool notes

The tools' known limits (what each leaves out, which ignore the seed, timeouts) are listed once, in the README
(Layouts, Known limits); update that list when a tool changes. Implementation notes that go with them:

- Open Meta Maps (`open-meta-maps`) runs `project.py compose --gem … --out … --source-paths` under
  `.tools/Open-Meta-Maps` and reads the Escher JSON. Needs Atlas DB / Node / libavoid (`project.py setup`). Coverage
  follows Atlas matches (unmatched nodes may be absent). Its job process pins `PYTHONHASHSEED=0`; the parent tool
  env still gets the run seed via `_tool_env`. Reuse of curated maps is its feature (user, 2026-11-30): its Atlas
  holds the gallery's maps, BRENDA's map and Reactome diagrams, so it can copy a reference. Noted, not penalised:
  `external.map_reuse` reads its `reaction_provenance.json` into `Drawing.info` (columns `reused_share`,
  `reused_sources`; caption, summary median), and `metrics.kept_in_place` (also for #18: without `align`, how much
  of a previous map stays in place) gives every layout's `reference_kept`.
- The tools' Python runs with `PYTHONHASHSEED` set to the seed (`external._tool_env`): MetaCarto's map depends on the
  order of Python's sets (e_coli_core: a different map in every process without it, the same map with it; another
  seed, another map). graphology's random start takes `rng` explicitly (`js/graph.mjs`): its default is the
  `Math.random` found at import, before the seeded one replaces it.
- ELK doesn't use `Math.random` either (its own generator, option `elk.randomSeed`, default 1): `js/layout.mjs` passes
  the run's seed as **seed + 1** (negative seeds as they are), because ELK takes 0 as "seed from the system clock"
  (not reproducible). Default seed 0 = ELK seed 1 = the drawings from before (Soroush found it in #22: every run used
  seed 1). Force, layered and stress use the seed (so across seeds they now differ), mrtree doesn't. Don't pass the
  seed unchanged and don't make 0 reach ELK.
- small-pathway-layout: its Escher map keeps the SBML ids (since its c3f77d8; before, most metabolites didn't match
  the model). Don't take models from its `examples/` (an IMD map not cleared for publishing, PSS data).
- The compound layouts (`*-compartments`, iVis-at-Bilkent) expect every node in a compartment; reactions (which
  SBML doesn't put in compartments, except an optional Level 3 attribute) get the compartment of their reactants
  and products (`graph.reaction_compartment`; the `reactions` option of `_cytoscape`), transports none.
- Graphviz runs in a clean Python process (#21): through pygraphviz in a process that had read an SBML model,
  fdp gave a different drawing for the same seed from one process to the next (issue #4). sfdp is reproducible
  only as the first layout in a process.
- `js/layout.mjs` must exit after writing its output: cola and ELK leave timers or workers that keep Node alive.
- `js/graph.mjs` runs graphology's ForceAtlas2 (+ noverlap) and Reagraph's `layoutProvider` headless (importing
  `reagraph` pulls in React and three.js, which load in Node without a display). Reagraph lays out with node radius
  1 (sizes are set after the layout) and draws spheres of radius 10: those are its own sizes. Plain ForceAtlas2 has
  none (Sigma.js sizes nodes in screen pixels). Reagraph's tree/radial (d3-force DAG modes) and hierarchical
  (d3-hierarchy) layouts aren't used: they need acyclic graphs or trees. NVL (Neo4j) is left out: its licence allows
  it only with Neo4j's commercial products.
- Downloads use a short timeout: where IPv6 is unreachable, Python tries it first and waits.

## Git

- Commit only when asked; never commit `data/`, `results/`, `.tools/` or `node_modules/`.
- Results are published only through the `gh-pages` site, not committed to `main`.
