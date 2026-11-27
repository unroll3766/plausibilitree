"""
shrub_outputs.py: per-shrub individual outputs, mirroring the per-tree ones.

For every shrub in a plot this writes the plot-level shrub index
(plot_placement/textual/<plot>_shrub_index.json) carrying each shrub's
geometry and sampled-shape volumes; from there build_info.py copies them
into each shrub's info JSON under individual_shrubs/<tag>/textual/.

Each shrub's volume is NOT a per-object file (2026-11 review, item W24),
and individual shrubs carry NO deep_learning/ folder (owner ruling
2026-11-27, item W32): no per-shrub canopy/stem rasters or bbox/hull JSONs
are written. Per-shrub clouds are not written here either (item W6): the
extraction stage crops them from the plot cloud on demand.
"""

from __future__ import annotations

import json
import os

import numpy as np

import layout
import schema
from las import read_canonical_las


def _shrub_uid(sid):
    return f"{int(sid):03d}"


def build_shrub_outputs(plot_dir, plot_uid, shrub_geom, verbose=False):
    """Write the plot-level shrub index from the plot understory cloud.

    shrub_geom: {shrub_id: {height_m, width_m, center_xy, primitive_volume_m3,
                            mesh_volume_m3, ...}} from gen_shrub_layer.
    """
    understory_las = layout.plot_path(plot_dir, plot_uid, "understory_las",
                                      create=False)
    if not os.path.exists(understory_las):
        if verbose:
            print(f"{plot_uid}: no understory cloud; skipping shrub outputs")
        return 0

    xyz, cols = read_canonical_las(understory_las, level="plot")
    sem = cols["semantic_code"].astype(int)
    sid = cols["shrub_id"].astype(int)

    shrub_pt = sem == schema.SEM_SHRUB
    written = 0
    shrub_index = []

    for s in sorted(shrub_geom):
        geom = shrub_geom[s]
        uid = _shrub_uid(s)
        mine = shrub_pt & (sid == s)
        n_pts = int(mine.sum())

        # (per-shrub sub-clouds retired, item W6: the plot understory
        # cloud + shrub_id are the record; extraction crops them on demand.
        # Per-shrub deep_learning maps are gone too, item W32.)

        # full per-shrub record for the plot-level index: the geometry and
        # the sampled-shape volumes (primitive + mesh) that build_info
        # copies into the shrub info JSONs (volume JSONs are retired,
        # 2026-11 review item W24)
        shrub_index.append({
            "shrub_id": int(s), "shrub_uid": uid, "n_points": n_pts,
            "height_m": geom["height_m"],
            "width_m": geom["width_m"],
            "base_z_m": geom.get("base_z_m", 0.0),
            "center_xy": geom["center_xy"],
            "volume_m3": {
                "primitive": geom["primitive_volume_m3"],
                "mesh": geom["mesh_volume_m3"],
            },
        })
        written += 1

    # plot-level shrub index in the scene textual dir
    idx_dir = os.path.join(plot_dir, layout.PLOT_PLACEMENT, "textual")
    os.makedirs(idx_dir, exist_ok=True)
    with open(os.path.join(idx_dir, f"{plot_uid}_shrub_index.json"), "w") as f:
        json.dump({"plot_uid": plot_uid, "n_shrubs": written,
                   "shrubs": shrub_index}, f, indent=2)

    if verbose:
        print(f"{plot_uid}: wrote shrub index with {written} shrub(s)")
    return written
