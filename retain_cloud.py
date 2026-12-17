"""
retain_cloud.py: cloud retention — the pipeline's final stage (spec item W33).

Only the last processed plot cloud is kept: plot_placement/las/ ends up with
a single cloud, the newest of understory > terrain > trimmed > raw
(layout.CLOUD_STAGES) that the pipeline produced. The earlier variants are
deleted once the final stage (build_info) has consumed them.

The scene JSON is pruned to match (every link must resolve): plot_files
keeps only the surviving cloud link, the stem_map / canopy_map blocks'
source_cloud is re-pointed at the survivor, and stage-record cloud links
(terrain.plot_terrain_las, understory.plot_understory_las) whose file was
retained away are dropped. Per-object clouds under individual_trees/ and
individual_shrubs/ are untouched (the extraction stage writes a single cloud
per object already).

Idempotent and safe to re-run (a plot with one cloud is a no-op), so batch
runs stay resumable.

    python retain_cloud.py plot_11519.csv
"""

from __future__ import annotations

import argparse
import json
import os

import layout


def retain_last_cloud(plot_dir: str, plot_uid: str, verbose: bool = True):
    """Keep only the newest plot cloud; prune the scene JSON. Returns the
    surviving stage name (or None when the plot has no cloud at all)."""
    stages = layout.existing_cloud_stages(plot_dir, plot_uid)
    if not stages:
        if verbose:
            print(f"{plot_uid}: no plot cloud in "
                  f"{layout.plot_las_dir(plot_dir)}; nothing to retain")
        return None
    survivor = stages[0]

    # delete the superseded variants (canonical .laz and legacy .las)
    las_dir = layout.plot_las_dir(plot_dir)
    removed = []
    for s in stages[1:]:
        for ext in (".laz", ".las"):
            p = os.path.join(las_dir, f"{plot_uid}_{s}{ext}")
            if os.path.exists(p):
                os.remove(p)
                removed.append(f"{s}{ext}")

    # prune the scene JSON so every link still resolves
    scene_path = layout.plot_path(plot_dir, plot_uid, "scene", create=False)
    if os.path.exists(scene_path):
        with open(scene_path) as f:
            scene = json.load(f)
        survivor_rel = layout.plot_rel(plot_dir, plot_uid,
                                       f"{survivor}_las")
        pf = scene.get("plot_files")
        if isinstance(pf, dict):
            for s in layout.CLOUD_STAGES:
                key = f"{s}_las"
                if s != survivor and key in pf:
                    pf.pop(key)
            pf[f"{survivor}_las"] = survivor_rel
        for block in ("stem_map", "canopy_map"):
            b = scene.get(block)
            if isinstance(b, dict) and "source_cloud" in b:
                b["source_cloud"] = survivor_rel
        root = os.path.dirname(os.path.abspath(plot_dir))
        for block, key in (("terrain", "plot_terrain_las"),
                           ("understory", "plot_understory_las")):
            b = scene.get(block)
            if isinstance(b, dict) and key in b:
                if not os.path.exists(os.path.join(root, b[key])):
                    b.pop(key)
        layout.write_json_atomic(scene_path, scene)

    if verbose:
        print(f"{plot_uid}: retained {survivor} cloud"
              + (f", removed {', '.join(removed)}" if removed else " (only cloud)"))
    return survivor


def main():
    ap = argparse.ArgumentParser(
        description="Retain only the last processed plot cloud "
                    "(understory > terrain > trimmed > raw) and prune the "
                    "scene JSON links (spec item W33)")
    ap.add_argument("csv", nargs="+", help="plot table csv(s)")
    ap.add_argument("-d", "--plot-dir", default=None)
    args = ap.parse_args()
    for path in args.csv:
        plot_uid = os.path.splitext(os.path.basename(path))[0]
        plot_dir = args.plot_dir or os.path.join(
            os.path.dirname(os.path.abspath(path)), plot_uid)
        retain_last_cloud(plot_dir, plot_uid)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError) as e:
        raise SystemExit(f"{os.path.basename(__file__)}: {type(e).__name__}: {e}")
