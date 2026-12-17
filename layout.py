"""
layout.py: the canonical output directory layout for a plot.

Every path in the restructured output is defined here exactly once, so
the structure can evolve without hunting through the stage scripts. Nothing writes files here; these
functions only build paths and, by default, create the parent directory.

Layout (per plot):

    PLOT_UID/
      individual_trees/
        PLOT_UID_TREE_UID/
          textual/          generation + skeleton JSONs
          las/              per-tree cloud (extraction stage only)
      individual_shrubs/
        PLOT_UID_shrub_SHRUB_UID/
          textual/          shrub info JSONs
          las/              per-shrub cloud (extraction stage only)
      plot_placement/
        textual/            manifest.csv, scene JSON
        las/                the last processed cloud only (see CLOUD_STAGES)
        rasters/            plot DTM GeoTIFF
        deep_learning/
          stem_map/features|labels      plot-level only (derived)
          canopy_map/features|labels
        helios/             HELIOS++ scan simulation outputs (opt-in, item W8):
                            {tag}_survey.xml, scene/{tag}.xml + scene/{tag}.xyz,
                            {tag}_helios.laz (raw acquisition cloud),
                            {tag}_helios_run/ (HELIOS output dir), log

Individual trees and shrubs carry NO deep_learning/ folder (owner ruling
2026-11-27, spec item W32): the plot-level plot_placement/deep_learning/
is the only deep-learning output. Cloud retention (item W33): only the
last processed plot cloud is kept — the newest of understory > terrain >
trimmed > raw (CLOUD_STAGES below); the retain_cloud.py stage deletes the
earlier variants after the pipeline's final stage.

Clouds are canonically LAZ: filenames end in `.laz` and laspy compresses /
decompresses transparently through the `lazrs` backend. The path helpers
fall back to a legacy `.las` file when only that exists, so plots generated
before the switch remain readable without regeneration.
"""

from __future__ import annotations

import io
import json
import os
import tempfile

INDIVIDUAL_TREES = "individual_trees"
INDIVIDUAL_SHRUBS = "individual_shrubs"
PLOT_PLACEMENT = "plot_placement"


def write_text_atomic(path, text):
    """Write text to a temp file in the same directory, then os.replace, so a
    crash mid-write never leaves a truncated file at `path` (scene JSONs and
    parameter dictionaries are read back by later stages / the editor)."""
    d = os.path.dirname(path) or "."
    fd, tmp = tempfile.mkstemp(dir=d, prefix=os.path.basename(path) + ".",
                               suffix=".tmp")
    try:
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise


def write_json_atomic(path, obj, indent=2):
    """write_text_atomic(path, json.dumps(obj, indent=indent))."""
    buf = io.StringIO()
    json.dump(obj, buf, indent=indent)
    write_text_atomic(path, buf.getvalue())


# ---------------------------------------------------------------------------
# Tree-level artifacts:  key -> (subdir, filename template using {tag})
# ---------------------------------------------------------------------------

_TREE = {
    "generation":         ("textual", "{tag}_generation.json"),
    "raw_skeleton":       ("textual", "{tag}_raw_skeleton.json"),
    "trimmed_skeleton":   ("textual", "{tag}_trimmed_skeleton.json"),

    "raw_las":            ("las", "{tag}_raw.laz"),
    "trimmed_las":        ("las", "{tag}_trimmed.laz"),
    "terrain_las":        ("las", "{tag}_terrain.laz"),
    "understory_las":     ("las", "{tag}_understory.laz"),
}


# ---------------------------------------------------------------------------
# Plot-level artifacts
# ---------------------------------------------------------------------------

_PLOT = {
    "manifest":           ("textual", "manifest.csv"),
    "scene":              ("textual", "{tag}_scene.json"),

    "raw_las":            ("las", "{tag}_raw.laz"),
    "trimmed_las":        ("las", "{tag}_trimmed.laz"),
    "terrain_las":        ("las", "{tag}_terrain.laz"),
    "understory_las":     ("las", "{tag}_understory.laz"),

    "stem_feature_raw":   ("deep_learning/stem_map/features",
                           "{tag}_stem_map_raw.tif"),
    "stem_label_raw":     ("deep_learning/stem_map/labels",
                           "{tag}_stem_mask_raw.tif"),
    "dtm_tif":            ("rasters", "{tag}_dtm.tif"),

    "canopy_feature_raw": ("deep_learning/canopy_map/features",
                           "{tag}_canopy_map_raw.tif"),
    "canopy_label_raw":   ("deep_learning/canopy_map/labels",
                           "{tag}_canopy_mask_raw.tif"),

    # HELIOS++ scan simulation (opt-in stage, spec item W8): plot-level
    # files only, in both json and parquet store modes (no parquet columns)
    "helios_survey":      ("helios", "{tag}_survey.xml"),
    "helios_scene":       ("helios/scene", "{tag}.xml"),
    "helios_xyz":         ("helios/scene", "{tag}.xyz"),
    "helios_las":         ("helios", "{tag}_helios.laz"),
    "helios_run_dir":     ("helios", "{tag}_helios_run"),   # a directory
    "helios_log":         ("helios", "{tag}_helios_log.txt"),
}


# ---------------------------------------------------------------------------
# Shrub-level artifacts: shrubs have raw / understory clouds and a per-shrub
# volume carried by the plot shrub index. Shrubs have no trimmed/skeleton
# stage, no volume JSON (2026-11 review, item W24) and no deep_learning/
# folder (owner ruling 2026-11-27, item W32).
# ---------------------------------------------------------------------------

_SHRUB = {
    "raw_las":            ("las", "{tag}_raw.laz"),
    "understory_las":     ("las", "{tag}_understory.laz"),
}


def shrub_tag(plot_uid: str, shrub_uid: str) -> str:
    return f"{plot_uid}_shrub_{shrub_uid}"


def _resolve_cloud(path: str) -> str:
    """Cloud paths are canonically `.laz` (laspy writes LAZ-compressed data
    for a `.laz` target and decompresses transparently on read). A legacy
    `.las` file wins when the `.laz` one does not exist, so plots generated
    before the switch keep working without regeneration."""
    if path.endswith(".laz") and not os.path.exists(path):
        legacy = path[:-4] + ".las"
        if os.path.exists(legacy):
            return legacy
    return path


def cloud_file(directory: str, base: str) -> str:
    """Path of a point-cloud file whose name is `base` (no extension) in
    `directory`: the canonical `.laz` name, or the legacy `.las` file when
    only that exists. For flat-stage paths (generation/assembly) that do
    not go through the key-based path functions."""
    laz = os.path.join(directory, base + ".laz")
    legacy = os.path.join(directory, base + ".las")
    if not os.path.exists(laz) and os.path.exists(legacy):
        return legacy
    return laz


# ---------------------------------------------------------------------------
# Plot-cloud stage chain and retention (spec item W33). CLOUD_STAGES is the
# processing order raw -> trimmed -> terrain -> understory, listed
# newest-first: retention keeps the first entry that exists and derived
# stages resolve a missing preferred source along the same order.
# ---------------------------------------------------------------------------

CLOUD_STAGES = ("understory", "terrain", "trimmed", "raw")


def plot_las_dir(plot_dir: str) -> str:
    return os.path.join(plot_dir, PLOT_PLACEMENT, "las")


def helios_dir(plot_dir: str) -> str:
    """plot_placement/helios/ — HELIOS++ scan stage outputs (item W8)."""
    return os.path.join(plot_dir, PLOT_PLACEMENT, "helios")


def existing_cloud_stages(plot_dir: str, plot_uid: str) -> list:
    """Plot-cloud stages that currently exist on disk, newest first."""
    d = plot_las_dir(plot_dir)
    return [s for s in CLOUD_STAGES
            if os.path.exists(cloud_file(d, f"{plot_uid}_{s}"))]


def resolve_cloud_stage(plot_dir: str, plot_uid: str, prefer=None,
                        order=CLOUD_STAGES):
    """(stage, path) of the plot cloud to use: `prefer` when its file exists,
    else the first existing stage in `order` (default: newest first).
    (None, None) when no plot cloud exists at all."""
    if prefer:
        p = plot_path(plot_dir, plot_uid, f"{prefer}_las", create=False)
        if os.path.exists(p):
            return prefer, p
    d = plot_las_dir(plot_dir)
    for s in order:
        p = cloud_file(d, f"{plot_uid}_{s}")
        if os.path.exists(p):
            return s, p
    return None, None


def shrub_dir(plot_dir: str, plot_uid: str, shrub_uid: str) -> str:
    return os.path.join(plot_dir, INDIVIDUAL_SHRUBS,
                        shrub_tag(plot_uid, shrub_uid))


def shrub_path(plot_dir: str, plot_uid: str, shrub_uid: str, key: str,
               create: bool = True) -> str:
    """Absolute path to a shrub-level artifact identified by `key`."""
    sub, tmpl = _SHRUB[key]
    tag = shrub_tag(plot_uid, shrub_uid)
    d = os.path.join(shrub_dir(plot_dir, plot_uid, shrub_uid), sub)
    if create:
        os.makedirs(d, exist_ok=True)
    return _resolve_cloud(os.path.join(d, tmpl.format(tag=tag)))


def shrub_rel(plot_dir: str, plot_uid: str, shrub_uid: str, key: str) -> str:
    return _rel(plot_dir, shrub_path(plot_dir, plot_uid, shrub_uid, key,
                                     create=False), plot_uid)


def tree_tag(plot_uid: str, tree_uid: str) -> str:
    return f"{plot_uid}_{tree_uid}"


def tree_dir(plot_dir: str, plot_uid: str, tree_uid: str) -> str:
    return os.path.join(plot_dir, INDIVIDUAL_TREES, tree_tag(plot_uid, tree_uid))


def tree_path(plot_dir: str, plot_uid: str, tree_uid: str, key: str,
              create: bool = True) -> str:
    """Absolute path to a tree-level artifact identified by `key`."""
    sub, tmpl = _TREE[key]
    tag = tree_tag(plot_uid, tree_uid)
    d = os.path.join(tree_dir(plot_dir, plot_uid, tree_uid), sub)
    if create:
        os.makedirs(d, exist_ok=True)
    return _resolve_cloud(os.path.join(d, tmpl.format(tag=tag)))


def plot_path(plot_dir: str, plot_uid: str, key: str,
              create: bool = True) -> str:
    """Absolute path to a plot-level artifact identified by `key`."""
    sub, tmpl = _PLOT[key]
    d = os.path.join(plot_dir, PLOT_PLACEMENT, sub)
    if create:
        os.makedirs(d, exist_ok=True)
    return _resolve_cloud(os.path.join(d, tmpl.format(tag=plot_uid)))


# ---------------------------------------------------------------------------
# Relative links for the scene JSON (from the collection root, i.e. the parent
# of the plot directory), using forward slashes for portability.
# ---------------------------------------------------------------------------

def _rel(plot_dir: str, abs_path: str, plot_uid: str) -> str:
    root = os.path.dirname(os.path.abspath(plot_dir))
    return os.path.relpath(abs_path, root).replace(os.sep, "/")


def tree_rel(plot_dir: str, plot_uid: str, tree_uid: str, key: str) -> str:
    return _rel(plot_dir, tree_path(plot_dir, plot_uid, tree_uid, key,
                                    create=False), plot_uid)


def plot_rel(plot_dir: str, plot_uid: str, key: str) -> str:
    return _rel(plot_dir, plot_path(plot_dir, plot_uid, key, create=False),
                plot_uid)
