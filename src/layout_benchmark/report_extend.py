"""The extension check in the report (issue #18): where ``OUT/extend.csv`` exists (``layout-benchmark extend``), a
table under each model's scores and one on the summary page. Nothing is shown where the check hasn't been run."""

from __future__ import annotations

import csv
import math
import statistics
from html import escape
from pathlib import Path

EXTEND = "extend.csv"
TITLE = "Building on a previous layout"
KEY = ("model", "layout", "scenario", "mode")
# the columns shown: (extend.csv column, header, what it measures)
SHOWN = [
    (
        "median_shift",
        "median shift",
        "median move of the nodes the two drawings share, as a share of the larger drawing's diagonal (lower is better)",
    ),
    ("kept_share", "kept", "share of the shared nodes kept in place, within 1% of the diagonal (higher is better)"),
    (
        "kept_share_aligned",
        "kept, aligned",
        "the same after one uniform scale and translation: a map kept but moved as a whole (higher is better)",
    ),
    ("score", "score", "the pathway layout scorer's score of the extended drawing (higher is better)"),
]
EXPLAIN = (
    "A share of the model's reactions is removed, the rest laid out, then the full model laid out again: "
    "<b>relayout</b> from scratch, <b>native</b> by the tool's own extension, <b>warm</b> starting from the reduced "
    "drawing, <b>pinned</b> holding it. Scenarios: <b>tail</b> a connected piece at one end, <b>random</b> reactions "
    "anywhere. A layout has rows only for the modes it has (see the README)."
)


def read_extend(out: Path) -> list[dict]:
    """The extension check's rows in ``out``; empty if it hasn't been run there. A row twice (same model, layout,
    scenario and mode, as from two tables joined) is refused: it would count twice in the medians."""
    path = out / EXTEND
    if not path.exists():
        return []
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    seen = set()
    for r in rows:
        key = tuple(r.get(k, "") for k in KEY)
        if key in seen:
            raise ValueError(f"{path}: {', '.join(key)} twice")
        seen.add(key)
    return rows


def _number(value) -> float | None:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(x) else x


def _cell(x: float | None) -> str:
    if x is None:
        return '<td data-v="">–</td>'
    v = f"{x:.3g}"
    return f'<td data-v="{v}">{v}</td>'


def _count(n: int) -> str:
    return f'<td data-v="{n}">{n}</td>'


def _table(first: list[str], extra: list[tuple[str, str]], body: list[str]) -> str:
    heads = [f"<th data-col={i}>{escape(h)}</th>" for i, h in enumerate(first)]
    heads += [
        f'<th data-col={i} title="{escape(t)}">{escape(h)}</th>' for i, (h, t) in enumerate(extra, start=len(first))
    ]
    return (
        f"<div class=scroll><table class=sortable><thead><tr>{''.join(heads)}</tr></thead>"
        f"<tbody>{''.join(body)}</tbody></table></div>"
    )


def _order(rows: list[dict]) -> list[dict]:
    return sorted(rows, key=lambda r: (r["layout"], r["scenario"], r["mode"]))


def model_table(model: str, rows: list[dict]) -> str:
    """A model's rows of the check: a row per layout, scenario and mode; a failed run as "failed" (its error on
    hover). Empty if the check has no row for the model."""
    mine = [r for r in rows if r["model"] == model]
    if not mine:
        return ""
    body = []
    for r in _order(mine):
        cells = [f"<td>{escape(r[k])}</td>" for k in ("layout", "scenario", "mode")]
        if r.get("error"):
            # a cell per column, as the sort script reads every row's cell i
            cells += [f'<td data-v="" title="{escape(r["error"])}">failed</td>'] * len(SHOWN)
        else:
            cells += [_cell(_number(r.get(c))) for c, _, _ in SHOWN]
        body.append(f"<tr>{''.join(cells)}</tr>")
    extra = [(h, t) for _, h, t in SHOWN]
    return f"<h4>{TITLE}</h4>" + _table(["layout", "scenario", "mode"], extra, body)


def summary_table(rows: list[dict]) -> str:
    """Per layout, scenario and mode: the median of each shown column over the models measured, how many were
    measured and how many failed. Empty without rows."""
    if not rows:
        return ""
    groups: dict[tuple[str, str, str], list[dict]] = {}
    for r in _order(rows):
        groups.setdefault((r["layout"], r["scenario"], r["mode"]), []).append(r)
    body = []
    for (layout, scenario, mode), rs in groups.items():
        ok = [r for r in rs if not r.get("error")]
        cells = [f"<td>{escape(x)}</td>" for x in (layout, scenario, mode)]
        for column, _, _ in SHOWN:
            values = [x for r in ok if (x := _number(r.get(column))) is not None]
            cells.append(_cell(statistics.median(values) if values else None))
        cells += [_count(len(ok)), _count(len(rs) - len(ok))]
        body.append(f"<tr>{''.join(cells)}</tr>")
    extra = [(h, "median over the models: " + t) for _, h, t in SHOWN]
    extra += [("models", "models measured"), ("failed", "runs that failed")]
    return (
        f"<h2 id=extend>{TITLE}</h2><p class=meta>{EXPLAIN} Per layout, scenario and mode: the median over the "
        "models (<code>layout-benchmark extend</code>, its own table).</p>"
        + _table(["layout", "scenario", "mode"], extra, body)
    )


__all__ = ["EXTEND", "model_table", "read_extend", "summary_table"]
