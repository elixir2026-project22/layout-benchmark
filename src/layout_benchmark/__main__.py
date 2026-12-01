import fcntl
import functools
import os
from contextlib import contextmanager
from pathlib import Path

import click

from .layouts import REGISTRY
from .report_extend import EXTEND
from .runner import read_results, write_results


@contextmanager
def locked(out: Path):
    """Hold OUT/.lock for a command that reads and rewrites OUT (results.csv is read once and rewritten whole, so
    two commands at once would overwrite each other's rows). A second command on the same folder stops at once."""
    out.mkdir(parents=True, exist_ok=True)
    f = (out / ".lock").open("a+")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        f.seek(0)
        holder = f.read().strip() or "?"
        f.close()
        raise click.ClickException(f"{out} is in use by another layout-benchmark command (pid {holder})") from None
    try:
        f.seek(0)
        f.truncate()
        f.write(str(os.getpid()))
        f.flush()
        yield
    finally:
        fcntl.flock(f, fcntl.LOCK_UN)
        f.close()


def _locks_out(command):
    """Run a command holding its ``out`` folder's lock (``locked``)."""

    @functools.wraps(command)
    def wrapper(*args, **kwargs):
        with locked(kwargs["out"]):
            return command(*args, **kwargs)

    return wrapper


@click.group()
def main():
    """Benchmark of automatic layout algorithms for pathway maps in SBML."""


@main.command("layouts")
def list_layouts():
    """List the layout algorithms, from the expected most promising to the least, with their group, documentation
    and, for those that need a tool of their own, whether it is set up under .tools/."""
    from .external import TOOLS_DIR

    for spec in REGISTRY:
        tool = (
            ""
            if spec.tool is None
            else f"\t{'set up' if (TOOLS_DIR / spec.tool).is_dir() else 'not set up'}: {spec.tool}"
        )
        click.echo(f"{spec.name}\t{spec.group}\t{spec.link}{tool}")


@main.command()
@click.argument("models", nargs=-1, required=True, type=click.Path(exists=True, path_type=Path))
@click.option("--layouts", "-l", default=None, help="Comma-separated layout names (default: all).")
@click.option("--out", "-o", default="results", type=click.Path(path_type=Path), help="Output folder.")
@click.option("--seed", default=0, show_default=True, help="Random seed.")
@click.option("--timeout", default=300.0, show_default=True, help="Seconds per layout run.")
@click.option("--metrics/--no-metrics", default=False, show_default=True, help="Also score the layouts.")
@click.option("--append", is_flag=True, help="Keep the other models already in OUT (their rows in results.csv).")
@click.option("--only", default=None, help="With a manifest: only these models (comma-separated names).")
@click.option(
    "--data",
    default="data",
    show_default=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="The manifest's cache of downloaded models (see `fetch`).",
)
@_locks_out
def run(models, layouts, out, seed, timeout, metrics, append, only, data):
    """Lay out SBML MODELS: a benchmark manifest (.yaml: sets, models, references, credits; fetched first with
    `fetch`), or SBML files (a <model>.sbgn or <model>.escher.json next to a model is its reference layout)."""
    from .datasets import stale
    from .layouts import LAYOUTS
    from .manifest import load
    from .runner import run as run_all

    names = [x.strip() for x in layouts.split(",")] if layouts else None
    if unknown := [n for n in names or [] if n not in LAYOUTS]:
        raise click.UsageError(f"unknown layouts: {', '.join(unknown)}")
    sets = None
    if len(models) == 1 and models[0].suffix in (".yaml", ".yml"):
        sets, specs = load(models[0], data)
        if only:
            wanted = {x.strip() for x in only.split(",")}
            specs = [s for s in specs if s.name in wanted]
            if missing := wanted - {s.name for s in specs}:
                raise click.UsageError(f"not in the manifest: {', '.join(sorted(missing))}")
        if absent := stale(specs, data):
            raise click.UsageError(
                f"not fetched, or fetched from another source: {absent[0]} ({len(absent)} files); "
                f"run `fetch {models[0]}`"
            )
    else:
        specs = list(models)
    path = run_all(specs, names, out, seed, timeout, metrics, append, sets)
    click.echo(f"results: {path}")


@main.command()
@click.argument("out", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option(
    "--manifest",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Take sets, reference files, links and credits from this manifest (for runs made without it).",
)
@click.option(
    "--data",
    default="data",
    show_default=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="The manifest's cache of downloaded models (see `fetch`).",
)
@_locks_out
def render(out, manifest, data):
    """Draw the pictures in OUT again from the saved positions (OUT/<model>/<layout>.json), with the current
    renderer and scale, and write OUT/index.html (without running the layouts)."""
    import json

    from .drawing import Drawing
    from .reference import reference_drawing
    from .render import to_svg
    from .report import write_report

    rows = read_results(out)
    if manifest and rows:
        rows = _apply_manifest(out, rows, manifest, data)
    pathways = _pathways(rows)  # for compartment colours, names and reference boxes
    # every saved drawing (also of a run still going, whose newest models are not in results.csv yet)
    n = 0
    for path in sorted(out.glob("*/*.json")):
        drawing = Drawing.from_json(json.loads(path.read_text()))
        pathway, reference = pathways.get(path.parent.name, (None, None))
        if path.stem == "reference" and reference:
            # a reference is data, not a run: built again from its file (nodes and compartments in its own
            # coordinates), so older saved references (scaled, or without compartments) are replaced
            drawing = reference_drawing(pathway, *reference) or drawing
            path.write_text(json.dumps(drawing.to_json(), indent=1))
        title = f"{path.parent.name}: {path.stem}"
        path.with_suffix(".svg").write_text(to_svg(drawing.normalised(), title, pathway))
        n += 1
    if not rows:
        click.echo(f"{n} pictures (no results.csv yet: report not rewritten)")
        return
    click.echo(f"{n} pictures; report: {write_report(out, rows)}")


@main.command()
@click.argument("out", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--layouts", "-l", default=None, help="Comma-separated layout names (default: all).")
@click.option("--only", default=None, help="Only these models (comma-separated names).")
@click.option(
    "--manifest",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Take reference files from this manifest (for runs made without it).",
)
@click.option(
    "--data",
    default="data",
    show_default=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="The manifest's cache of downloaded models (see `fetch`).",
)
@click.option("--timeout", default=600.0, show_default=True, help="Seconds per drawing.")
@click.option("--jobs", "-j", default=1, show_default=True, help="Drawings scored at once (processes).")
@_locks_out
def score(out, layouts, only, manifest, data, timeout, jobs):
    """Compute the metrics of the layouts in OUT from their saved drawings (OUT/<model>/<layout>.json, in each
    tool's own coordinates) and write them into OUT/results.csv (without running the layouts; other columns are
    kept). References are read again from their files, as in `render`. Each drawing is scored in its own process
    with a timeout, JOBS at a time; a drawing that fails or times out gets no metrics and its reason in the
    metrics_error column."""
    import json
    import time

    from .drawing import Drawing
    from .metrics import METRICS
    from .reference import reference_drawing
    from .report import write_report
    from .runner import REFERENCE, score_drawings

    rows = read_results(out)
    if manifest:  # the manifest's files, references and credits, kept in the rows written below (issue #34)
        rows = _with_manifest(out, rows, manifest, data)
    pathways = _pathways(rows)
    wanted_layouts = {x.strip() for x in layouts.split(",")} if layouts else None
    wanted_models = {x.strip() for x in only.split(",")} if only else None
    todo: dict[str, list[int]] = {}  # model -> indexes of its rows to score
    for i, row in enumerate(rows):
        model, name = row["model"], row["layout"]
        if (wanted_models and model not in wanted_models) or model not in pathways:
            continue
        if row.get("error") or not (out / model / f"{name}.json").exists():
            continue
        if wanted_layouts and name not in wanted_layouts:
            continue
        todo.setdefault(model, []).append(i)

    def tasks():
        for model, indexes in todo.items():
            pathway, ref = pathways[model]
            folder = out / model
            reference = reference_drawing(pathway, *ref) if ref else None
            if ref and reference is None and (folder / f"{REFERENCE}.json").exists():
                reference = Drawing.from_json(json.loads((folder / f"{REFERENCE}.json").read_text()))
            for i in indexes:
                name = rows[i]["layout"]
                drawing = (
                    reference
                    if name == REFERENCE and reference
                    else Drawing.from_json(json.loads((folder / f"{name}.json").read_text()))
                )
                yield i, drawing, pathway, reference if name != REFERENCE else None, name

    left = {model: len(indexes) for model, indexes in todo.items()}
    start, failed = time.perf_counter(), {model: 0 for model in todo}
    for i, values, error in score_drawings(tasks(), timeout, jobs):
        row = rows[i]
        for m in METRICS:  # no stale values from an earlier scoring
            row.pop(m.column, None)
        row.update(values or {})
        row["metrics_error"] = error or (values or {}).get("metrics_error", "")
        model = row["model"]
        if error:
            failed[model] += 1
            click.echo(f"  {model} {row['layout']}: {error}")
        left[model] -= 1
        if not left[model]:
            write_results(out, rows)  # after each model: a stopped run keeps what is done
            n = len(todo[model])
            click.echo(f"{model:40} {n:3} drawings, {failed[model]} failed  ({time.perf_counter() - start:8.1f}s)")
    click.echo(f"results: {out / 'results.csv'}; report: {write_report(out, rows)}")


@main.command()
@click.argument("out", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option(
    "--manifest",
    type=click.Path(exists=True, dir_okay=False, path_type=Path),
    default=None,
    help="Take sets, reference files, links and credits from this manifest (for runs made without it).",
)
@click.option(
    "--data",
    default="data",
    show_default=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="The manifest's cache of downloaded models (see `fetch`).",
)
@_locks_out
def report(out, manifest, data):
    """Write OUT/index.html again from OUT/results.csv (without running the layouts)."""

    from .report import write_report

    rows = read_results(out)
    if manifest:
        rows = _apply_manifest(out, rows, manifest, data)
    click.echo(f"report: {write_report(out, rows)}")


@main.command()
@click.argument("out", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.option("--layouts", "-l", default=None, help="Comma-separated layout names (default: all).")
@click.option("--force", is_flag=True, help="Overwrite versions already recorded.")
@_locks_out
def versions(out, layouts, force):
    """Record the current version of each layout's tool and packages (column tool_version) on the rows of OUT that
    have none: for runs made before versions were recorded, while the tools are still at the versions that made
    them. `run` records them itself."""

    from .report import write_report
    from .versions import tool_version

    rows = read_results(out)
    wanted = {x.strip() for x in layouts.split(",")} if layouts else None
    n = 0
    for row in rows:
        if (wanted and row["layout"] not in wanted) or (row.get("tool_version") and not force):
            continue
        row["tool_version"] = tool_version(row["layout"])
        n += bool(row["tool_version"])
    write_results(out, rows)
    click.echo(f"{n} rows given a version; report: {write_report(out, rows)}")


@main.command()
@click.argument("out", type=click.Path(exists=True, file_okay=False, path_type=Path))
@click.argument("site", type=click.Path(file_okay=False, path_type=Path))
@click.option("--name", default=None, help="Folder name of the run in the site (default: OUT's name).")
@_locks_out
def publish(out, site, name):
    """Copy the run in OUT into SITE (a folder for GitHub Pages) as SITE/<name>/: the pictures, positions and
    results, with a report without local-file links; SITE/index.html lists the runs."""
    import shutil

    from .report import write_report

    name = name or out.name
    rows = read_results(out)
    if not rows:  # checked before anything in SITE is removed
        raise click.ClickException(f"no results in {out / 'results.csv'}: nothing to publish")
    dest = site / name
    if dest.exists():
        shutil.rmtree(dest)
    dest.mkdir(parents=True)
    for model in {r["model"] for r in rows}:
        if (out / model).is_dir():
            shutil.copytree(out / model, dest / model, ignore=shutil.ignore_patterns("*.png"))
    public_rows = [{k: v for k, v in r.items() if k not in ("source", "reference_file")} for r in rows]  # no paths
    if (out / "sets.json").exists():
        shutil.copy(out / "sets.json", dest / "sets.json")
    if (out / "reproducibility.csv").exists():  # the reproducibility check, shown in the report
        shutil.copy(out / "reproducibility.csv", dest / "reproducibility.csv")
    if (out / EXTEND).exists():  # the extension check, shown in the report
        shutil.copy(out / EXTEND, dest / EXTEND)
    write_results(dest, public_rows)
    write_report(dest, rows, local=False)
    write_site_index(site)
    click.echo(f"site: {site / 'index.html'}")


DOCS_FOLDER = "api"  # the API docs in the site, published by .github/workflows/docs.yml, not by publish


def write_site_index(site: Path) -> None:
    """SITE/index.html: the runs in SITE (each folder with an index.html, except the API docs) and links to the
    code and the API docs."""
    from html import escape

    runs = sorted(p.name for p in site.iterdir() if p.name != DOCS_FOLDER and (p / "index.html").exists())
    items = "".join(f'<li><a href="{escape(r)}/index.html">{escape(r)}</a></li>' for r in runs)
    (site / "index.html").write_text(
        "<!doctype html><meta charset=utf-8><title>Layout benchmark</title>"
        "<style>body{font-family:system-ui,sans-serif;margin:24px}</style>"
        "<h1>Layout benchmark</h1><p>BioHackathon Europe 2026, project 22 (Open Pathway Maps). "
        '<a href="https://github.com/elixir2026-project22/layout-benchmark">Code</a> · '
        f'<a href="{DOCS_FOLDER}/index.html">API docs</a>.</p>'
        f"<ul>{items}</ul>"
    )
    (site / ".nojekyll").write_text("")


@main.command()
@click.argument("manifest", type=click.Path(exists=True, dir_okay=False, path_type=Path))
@click.option(
    "--data",
    default="data",
    show_default=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="Where to cache the models (<data>/<set>/).",
)
@click.option("--refresh", is_flag=True, help="Resolve GitHub refs and globs again, and download everything again.")
def fetch(manifest, data, refresh):
    """Download the models of MANIFEST, with their references and companion files, into DATA; Escher maps of
    `convert: escher` sets become models. Writes DATA/manifest.lock.json (the commits and expanded globs), so the
    other commands need no network."""
    from .datasets import fetch as fetch_all

    specs = fetch_all(manifest, data, refresh)
    remote = sum(1 for s in specs if s.url)
    click.echo(f"{len(specs)} models ({remote} fetched into {data}, {len(specs) - remote} local)")


@main.command()
@click.argument("models", nargs=-1, required=True, type=click.Path(exists=True, path_type=Path))
@click.option("--layouts", "-l", default=None, help="Comma-separated layout names (default: all).")
@click.option(
    "--out",
    "-o",
    default="reproducibility.csv",
    show_default=True,
    type=click.Path(dir_okay=False, path_type=Path),
    help="The table to write.",
)
@click.option("--seed", default=0, show_default=True, help="Random seed, the same for both runs.")
@click.option("--timeout", default=300.0, show_default=True, help="Seconds per layout run.")
@click.option("--only", default=None, help="With a manifest: only these models (comma-separated names).")
@click.option(
    "--data",
    default="data",
    show_default=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="The manifest's cache of downloaded models (see `fetch`).",
)
@click.option(
    "--against",
    default=None,
    type=click.Path(exists=True, file_okay=False, path_type=Path),
    help="A benchmark run's folder (made with the same seed): its saved drawings are the first runs, so each layout "
    "runs only once more.",
)
@click.option(
    "--seeds",
    default=None,
    help="Comma-separated seeds (at least two): instead of the same seed twice, each layout once per seed, each "
    "drawing compared with the first seed's. Writes its own table (columns `SEED_COLUMNS`), not one the report reads.",
)
def reproducibility(models, layouts, out, seed, timeout, only, data, against, seeds):
    """Lay out each of MODELS (a manifest or SBML files, as for `run`) twice with the same seed and compare the
    two drawings: exact, congruent (the same drawing moved, turned or mirrored) or differs. Writes one row per
    model and layout to OUT; it does not touch a results folder. Written as `<results>/reproducibility.csv`, the
    report of that results folder shows it (next `report` or `render`). With `--seeds`: how much each layout's
    drawing depends on its seed, one row per model, layout and seed after the first."""
    import csv

    from .reproducibility import COLUMNS, SEED_COLUMNS, across_seeds, check

    seed_list = None
    if seeds is not None:
        try:
            seed_list = [int(x) for x in seeds.split(",") if x.strip()]
        except ValueError as e:
            raise click.UsageError(f"--seeds: integers separated by commas ({e})") from e
        if len(set(seed_list)) < 2 or len(set(seed_list)) != len(seed_list):
            raise click.UsageError("--seeds: at least two distinct seeds")
        if against is not None:
            raise click.UsageError(
                "--seeds and --against can't be combined: --against compares with a saved run of one seed"
            )

    layout_names, items, names = _layouts_and_models(models, layouts, only, data)

    counts: dict[str, dict[str, int]] = {}
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=SEED_COLUMNS if seed_list else COLUMNS)
        writer.writeheader()
        rows = (
            across_seeds(items, layout_names, seed_list, timeout, names=names)
            if seed_list
            else check(items, layout_names, seed, timeout, names=names, against=against)
        )
        for row in rows:
            writer.writerow(row)
            f.flush()  # a stopped run keeps the rows that finished
            per_layout = counts.setdefault(row["layout"], {})
            per_layout[row["verdict"]] = per_layout.get(row["verdict"], 0) + 1
    for name in layout_names:
        verdicts = ", ".join(f"{v} {n}" for v, n in sorted(counts.get(name, {}).items()))
        click.echo(f"{name}\t{verdicts}")
    click.echo(f"reproducibility: {out}")


def _layouts_and_models(models, layouts, only, data):
    """The layout names (checked) and the models of a command that takes MODELS as `run` does (a manifest, with
    `--only` and a cache that must be fresh, or SBML files): (layout names, models, the models' names as `run` names
    them)."""
    from .datasets import stale
    from .layouts import LAYOUTS
    from .manifest import load, model_names

    layout_names = [x.strip() for x in layouts.split(",")] if layouts else list(LAYOUTS)
    if unknown := [n for n in layout_names if n not in LAYOUTS]:
        raise click.UsageError(f"unknown layouts: {', '.join(unknown)}")
    if len(models) == 1 and models[0].suffix in (".yaml", ".yml"):
        _, specs = load(models[0], data)
        if only:
            wanted = {x.strip() for x in only.split(",")}
            specs = [s for s in specs if s.name in wanted]
            if missing := wanted - {s.name for s in specs}:
                raise click.UsageError(f"not in the manifest: {', '.join(sorted(missing))}")
        if absent := stale(specs, data):
            raise click.UsageError(
                f"not fetched, or fetched from another source: {absent[0]} ({len(absent)} files); "
                f"run `fetch {models[0]}`"
            )
        items = specs
        unnamed = model_names([s.path for s in specs if not s.name])
        names = {s.path: s.name or unnamed[s.path] for s in specs}  # as `run` names them
    else:
        items = list(models)
        names = model_names(items)
    return layout_names, items, names


@main.command()
@click.argument("models", nargs=-1, required=True, type=click.Path(exists=True, path_type=Path))
@click.option("--layouts", "-l", default=None, help="Comma-separated layout names (default: all).")
@click.option(
    "--out",
    "-o",
    default="extend.csv",
    show_default=True,
    type=click.Path(dir_okay=False, path_type=Path),
    help="The table to write.",
)
@click.option("--seed", default=0, show_default=True, help="Random seed: the reactions removed and the layouts.")
@click.option("--timeout", default=300.0, show_default=True, help="Seconds per layout run.")
@click.option("--only", default=None, help="With a manifest: only these models (comma-separated names).")
@click.option(
    "--data",
    default="data",
    show_default=True,
    type=click.Path(file_okay=False, path_type=Path),
    help="The manifest's cache of downloaded models (see `fetch`).",
)
@click.option(
    "--fraction",
    default=0.2,
    show_default=True,
    type=click.FloatRange(0, 1, min_open=True, max_open=True),
    help="The share of the reactions the reduced model leaves out.",
)
@click.option("--scenarios", default="tail,random", show_default=True, help="Comma-separated: tail, random.")
@click.option(
    "--modes",
    default="relayout,native",
    show_default=True,
    help="Comma-separated: relayout, native, warm, pinned (warm and pinned only for the layouts that honour them).",
)
def extend(models, layouts, out, seed, timeout, only, data, fraction, scenarios, modes):
    """Build on a previous layout: lay out each of MODELS (a manifest or SBML files, as for `run`) with some reactions
    removed, extend the drawing to the full model, and measure how far the nodes both drawings have moved, in the
    tool's own coordinates. `relayout`: the full model laid out again with the same seed (every layout); `native`:
    the tool's own way to extend a map (small-pathway-layout's --previous). Writes one row per model, layout,
    scenario and mode to OUT; it does not touch a results folder."""
    import csv

    from .extend import COLUMNS, MODES, SCENARIOS, check

    scenario_list = _choices("--scenarios", scenarios, SCENARIOS)
    mode_list = _choices("--modes", modes, MODES)
    layout_names, items, names = _layouts_and_models(models, layouts, only, data)
    out.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with out.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=COLUMNS)
        writer.writeheader()
        for row in check(items, layout_names, seed, timeout, names, fraction, scenario_list, mode_list):
            writer.writerow(row)
            f.flush()  # a stopped run keeps the rows that finished
            n += 1
    click.echo(f"{n} rows: {out}")


def _choices(option: str, value: str, allowed: tuple[str, ...]) -> tuple[str, ...]:
    chosen = tuple(x.strip() for x in value.split(",") if x.strip())
    bad = [x for x in chosen if x not in allowed]
    if bad or not chosen:
        raise click.UsageError(f"{option}: {', '.join(bad) or 'none given'}; one or more of {', '.join(allowed)}")
    return chosen


def _pathways(rows: list[dict]) -> dict:
    """Per model of a run: its pathway (read again from its SBML, with the gallery's SBGN classes, labels and
    compartment names where it has an SBGN reference) and its reference (file, kind)."""
    from .graph import read_sbml
    from .manifest import reference_kind
    from .reference import apply_gallery_classes

    out = {}
    for r in rows:
        if r["model"] in out or not r.get("source") or not Path(r["source"]).exists():
            continue
        pathway = read_sbml(r["source"], name=r["model"])
        ref_file, kind = r.get("reference_file"), r.get("reference_kind") or ""
        if ref_file and not kind:
            kind = "sbml-layout" if ref_file == r["source"] else reference_kind(Path(ref_file))
        if ref_file and kind == "sbgn":
            apply_gallery_classes(pathway, ref_file)
        out[r["model"]] = (pathway, (ref_file, kind) if ref_file else None)
    return out


def _with_manifest(out: Path, rows: list[dict], manifest: Path, data: Path) -> list[dict]:
    """Give an existing run's rows the sets, files, references, links and credits of a manifest (matched by model
    name; the rows are changed in place and returned) and save the manifest's set order in OUT/sets.json. Doesn't
    write results.csv: the caller does, once."""
    import json

    from .manifest import load

    sets, specs = load(manifest, data)
    by_name = {s.name: s for s in specs}
    for r in rows:
        spec = by_name.get(r["model"])
        if spec:
            r["set"] = spec.set
            r["source"] = str(spec.path.resolve())
            r["reference_file"] = str(spec.reference.resolve()) if spec.reference else ""
            r["reference_kind"] = spec.reference_kind or ""
            r["credit"] = spec.credit or ""
            r["licence"] = spec.licence or ""
            r["links"] = json.dumps(spec.links) if spec.links else ""
    (out / "sets.json").write_text(json.dumps([s.__dict__ for s in sets], indent=1))
    return rows


def _apply_manifest(out: Path, rows: list[dict], manifest: Path, data: Path) -> list[dict]:
    """``_with_manifest``, and the rows written back to OUT/results.csv (only if they changed)."""
    import copy

    before = copy.deepcopy(rows)
    rows = _with_manifest(out, rows, manifest, data)
    if rows != before or not (out / "results.csv").exists():
        write_results(out, rows)
    return rows


if __name__ == "__main__":
    main()
