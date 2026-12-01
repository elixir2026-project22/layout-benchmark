"""The benchmark manifest and fetching its sources."""

import pytest

from layout_benchmark.graph import read_sbml

from .conftest import _escher_map, make_sbml


def test_manifest(tmp_path):
    """Sets in order, globs relative to the manifest, references by pattern, credits; a model in two sets counts
    once (the first)."""
    from layout_benchmark.manifest import load

    (tmp_path / "maps").mkdir()
    for name in ("a", "b"):
        make_sbml(tmp_path / "maps" / f"{name}.xml", [("r", ["S"], ["P"], [])])
    (tmp_path / "maps" / "a.sbgn").write_text("<sbgn/>")
    (tmp_path / "benchmark.yaml").write_text(
        "sets:\n"
        "  - name: First\n    models: maps/a.xml\n    reference: '{stem}.sbgn'\n    credit: Map, CC BY 4.0\n"
        "  - name: Second\n    description: The rest\n    models: [maps/*.xml]\n"
    )
    sets, specs = load(tmp_path / "benchmark.yaml")
    assert [s.name for s in sets] == ["First", "Second"]
    assert sets[1].description == "The rest"
    assert [(s.path.name, s.set) for s in specs] == [("a.xml", "First"), ("b.xml", "Second")]
    assert specs[0].reference.name == "a.sbgn" and specs[0].credit == "Map, CC BY 4.0"
    assert specs[1].reference is None


def test_manifest_model_credit_and_licence_win_over_the_set(tmp_path):
    from layout_benchmark.manifest import load

    for m in ("a", "b"):
        make_sbml(tmp_path / f"{m}.xml", [("r", ["S"], ["P"], [])])
    (tmp_path / "benchmark.yaml").write_text(
        "sets:\n  - name: Models\n    credit: Set credit\n    licence: https://set.example/licence\n    models:\n"
        f"      - name: a\n        url: {tmp_path / 'a.xml'}\n        credit: Own credit\n"
        "        licence: https://own.example/licence\n"
        f"      - {tmp_path / 'b.xml'}\n"
    )
    _, specs = load(tmp_path / "benchmark.yaml")
    by_name = {s.name or s.path.stem: s for s in specs}
    assert (by_name["a"].credit, by_name["a"].licence) == ("Own credit", "https://own.example/licence")
    assert (by_name["b"].credit, by_name["b"].licence) == ("Set credit", "https://set.example/licence")


def test_manifest_escher_reference(tmp_path):
    """A reference pattern ending in .json is an Escher map; a plain model file finds <stem>.escher.json."""
    from layout_benchmark.manifest import load
    from layout_benchmark.runner import spec_for

    make_sbml(tmp_path / "a.xml", [("r", ["S"], ["P"], [])])
    (tmp_path / "a.escher.json").write_text("[]")
    (tmp_path / "benchmark.yaml").write_text(
        "sets:\n  - name: Maps\n    models: a.xml\n    reference: '{stem}.escher.json'\n"
    )
    _, specs = load(tmp_path / "benchmark.yaml")
    assert specs[0].reference.name == "a.escher.json" and specs[0].reference_kind == "escher"
    spec = spec_for(tmp_path / "a.xml")
    assert spec.reference.name == "a.escher.json" and spec.reference_kind == "escher"


def test_fetch_downloads_again_when_a_source_changes(tmp_path):
    """A cached file is kept only if it came from the URL the manifest gives now (recorded in the lock file); a
    changed source is downloaded again, and before that `stale` lists the file (run and reproducibility refuse it)."""
    from layout_benchmark.datasets import fetch, stale
    from layout_benchmark.manifest import load

    remote = tmp_path / "remote"
    remote.mkdir()
    make_sbml(remote / "old.xml", [("r_old", ["S"], ["P"], [])])
    make_sbml(remote / "new.xml", [("r_new", ["S"], ["P"], [])])
    manifest, data = tmp_path / "benchmark.yaml", tmp_path / "data"

    def point_to(name):
        manifest.write_text(
            f"sets:\n  - name: Set\n    models:\n      - name: m\n        url: {(remote / name).as_uri()}\n"
        )

    point_to("old.xml")
    (spec,) = fetch(manifest, data)
    assert list(read_sbml(spec.path).reactions) == ["r_old"]
    assert stale(load(manifest, data)[1], data) == []
    point_to("new.xml")  # same model name, so the same cached file
    assert stale(load(manifest, data, online=True)[1], data) == [spec.path]
    (spec,) = fetch(manifest, data)
    assert list(read_sbml(spec.path).reactions) == ["r_new"]
    assert stale(load(manifest, data)[1], data) == []


def test_fetch_caches_per_set(tmp_path):
    """Remote models are cached as <data>/<set>/<name><suffix>, with their reference (a pattern next to the source)
    and companions; Escher maps of a `convert: escher` set become a model and its reference; links and credits come
    from the manifest; the lock file is written."""
    import json

    from layout_benchmark.datasets import fetch
    from layout_benchmark.manifest import LOCK, load

    remote = tmp_path / "remote"
    (remote / "maps").mkdir(parents=True)
    make_sbml(remote / "F001.xml", [("r", ["S"], ["P"], [])])
    (remote / "F001.sbgn").write_text("<sbgn/>")
    (remote / "F001.json").write_text("{}")
    (remote / "maps" / "Test map.json").write_text(json.dumps(_escher_map()))
    url = remote.as_uri()
    (tmp_path / "benchmark.yaml").write_text(
        "sets:\n"
        "  - name: My Gallery\n    reference: '{stem}.sbgn'\n    credit: Maps, CC BY 4.0\n    models:\n"
        f"      - name: glycolysis\n        url: {url}/F001.xml\n        files: [{url}/F001.json]\n"
        "        page: https://example.org/glycolysis/\n"
        f"  - name: Escher maps\n    convert: escher\n    models: '{url}/maps/Test%20map.json'\n"
    )
    data = tmp_path / "data"
    specs = fetch(tmp_path / "benchmark.yaml", data)
    gallery, escher = specs
    assert gallery.path == data / "my-gallery" / "glycolysis.xml" and gallery.path.exists()
    assert gallery.reference == data / "my-gallery" / "glycolysis.sbgn" and gallery.reference.exists()
    assert (data / "my-gallery" / "glycolysis.json").exists()  # a companion, next to the model
    assert gallery.links == {
        "model": f"{url}/F001.xml",
        "reference": f"{url}/F001.sbgn",
        "page": "https://example.org/glycolysis/",
    }
    assert gallery.credit == "Maps, CC BY 4.0" and gallery.set == "My Gallery"
    assert escher.name == "test-map" and escher.reference_kind == "escher"
    assert list(read_sbml(escher.path).reactions) == ["R_PMANM"] and escher.reference.exists()
    assert (data / LOCK).exists()
    assert [s.path for s in load(tmp_path / "benchmark.yaml", data)[1]] == [gallery.path, escher.path]


def test_github_sources_are_pinned_to_their_commit(tmp_path, monkeypatch):
    """A GitHub glob expands over the tree of its ref's commit; files are downloaded and linked at that commit;
    the lock file lets the manifest be read again without network, and its absence says to fetch."""
    from layout_benchmark import manifest

    calls = []

    def github(url):
        calls.append(url)
        if url.endswith("/commits/main"):
            return {"sha": "abc123"}
        return {"tree": [{"path": p, "type": "blob"} for p in ("a.xml", "b.xml", "sub/c.xml", "a.sbgn")]}

    monkeypatch.setattr(manifest, "_github_json", github)
    (tmp_path / "benchmark.yaml").write_text(
        "sets:\n  - name: Repo\n    models: https://github.com/org/repo/blob/main/*.xml\n"
    )
    lock = {"commits": {}, "globs": {}}
    _, specs = manifest.load(tmp_path / "benchmark.yaml", tmp_path / "data", lock=lock, online=True)
    assert [s.name for s in specs] == ["a", "b"]  # * stays in its folder
    assert specs[0].url == "https://raw.githubusercontent.com/org/repo/abc123/a.xml"
    assert specs[0].links["model"] == "https://github.com/org/repo/blob/abc123/a.xml"
    assert len(calls) == 2
    _, again = manifest.load(tmp_path / "benchmark.yaml", tmp_path / "data", lock=lock)  # offline, from the lock
    assert [s.url for s in again] == [s.url for s in specs] and len(calls) == 2
    with pytest.raises(RuntimeError, match="fetch"):
        manifest.load(tmp_path / "benchmark.yaml", tmp_path / "data")  # no lock file yet
    assert manifest._match("IMD Maps/A/b c.json", "IMD Maps/**/*.json")
    assert manifest._match("IMD Maps/b.json", "IMD Maps/**/*.json")
