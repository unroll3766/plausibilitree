"""
dataset_store.py: the parquet dataset store (spec Section 8.2 "Dataset store
(parquet mode)", item W35).

In parquet mode (`run_pipeline.py --store parquet`, the default) the
per-tree/per-shrub JSON sidecars are not written; each plot directory carries
a Parquet partition at `<PLOT_UID>/dataset/`:

    trees.parquet     one row per tree (key tree_uid): plot_uid, tree_id,
                      func_group, x, y, generation_json, info_json,
                      raw_header_json, trimmed_header_json, tree_las_rel
    elements.parquet  one row per skeleton element per stage (key
                      tree_uid + stage + branch_uid): stage ("raw" /
                      "trimmed"), branch_order, length_m, radius_m,
                      volume_m3, source, destination_json, geometry_json
    shrubs.parquet    one row per shrub (key shrub_uid): plot_uid,
                      info_json, shrub_las_rel

Plot-level artifacts (scene JSON, manifest, plot info, DTM crop, shrub
index, retained LAZ cloud, deep_learning rasters) stay JSON/raster files.
The scene JSON carries "store": "parquet". The per-plot partition plus a
`.pipeline_done` marker (written by the pipeline after the final stage) is
the resume record: re-runs skip marked plots.

Tables are rewritten read-modify-write per stage (per-plot tables hold one
row per tree/shrub/element, so this is cheap); each write goes to a temp file
and is os.replace'd into place, so a crash mid-write cannot leave a truncated
table for readers. Requires pyarrow (pandas to_parquet/read_parquet).

Viewers read through here: skeleton_from_elements() rebuilds a skeleton
JSON dict from elements.parquet; export_plot_json() re-materializes the
Section 8.2 JSON sidecars for spot checks.
"""

from __future__ import annotations

import json
import os

import pandas as pd

DATASET_SUBDIR = "dataset"
TREES_TABLE = "trees.parquet"
ELEMENTS_TABLE = "elements.parquet"
SHRUBS_TABLE = "shrubs.parquet"
DONE_MARKER = ".pipeline_done"

ELEMENT_COLS = ["tree_uid", "stage", "branch_uid", "branch_order",
                "length_m", "radius_m", "volume_m3", "source",
                "destination_json", "geometry_json"]
TREE_COLS = ["tree_uid", "plot_uid", "tree_id", "func_group", "x", "y",
             "generation_json", "info_json",
             "raw_header_json", "trimmed_header_json", "tree_las_rel"]
SHRUB_COLS = ["shrub_uid", "plot_uid", "info_json", "shrub_las_rel"]


# ---------------------------------------------------------------------------
# paths / mode
# ---------------------------------------------------------------------------

def dataset_dir(plot_dir: str) -> str:
    return os.path.join(plot_dir, DATASET_SUBDIR)


def table_path(plot_dir: str, name: str) -> str:
    return os.path.join(dataset_dir(plot_dir), name)


def is_parquet_mode(plot_dir: str) -> bool:
    """True when the plot runs in parquet mode: the scene JSON says so, or a
    dataset partition exists (so a cleaned/partial plot still reads back)."""
    scene = os.path.join(plot_dir, "plot_placement", "textual")
    if os.path.isdir(scene):
        for fn in os.listdir(scene):
            if fn.endswith("_scene.json"):
                try:
                    with open(os.path.join(scene, fn)) as fh:
                        if json.load(fh).get("store") == "parquet":
                            return True
                except (json.JSONDecodeError, OSError):
                    pass
    return os.path.isdir(dataset_dir(plot_dir))


def mark_done(plot_dir: str) -> str:
    path = os.path.join(plot_dir, DONE_MARKER)
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("done\n")
    os.replace(tmp, path)
    return path


def is_done(plot_dir: str) -> bool:
    return os.path.isfile(os.path.join(plot_dir, DONE_MARKER))


# ---------------------------------------------------------------------------
# table IO (read-modify-write; per-plot tables are small)
# ---------------------------------------------------------------------------

def read_table(plot_dir: str, name: str, cols: list) -> pd.DataFrame:
    path = table_path(plot_dir, name)
    if not os.path.isfile(path):
        return pd.DataFrame(columns=cols)
    return pd.read_parquet(path)


def write_table(plot_dir: str, name: str, df: pd.DataFrame, cols: list) -> str:
    """Write the table atomically: parquet to a temp file in the same
    directory, then os.replace, so a crash mid-write cannot truncate the
    table readers see."""
    os.makedirs(dataset_dir(plot_dir), exist_ok=True)
    out = df.reindex(columns=cols)
    path = table_path(plot_dir, name)
    tmp = path + ".tmp"
    try:
        out.to_parquet(tmp, index=False)
        os.replace(tmp, path)
    except BaseException:
        try:
            os.remove(tmp)
        except OSError:
            pass
        raise
    return path


def upsert_row(plot_dir: str, name: str, cols: list, key_col: str,
               row: dict) -> str:
    """Insert or merge-update the row whose key_col matches row[key_col]:
    columns the new record leaves unset (None/NaN) keep their old values,
    so stage writers can update one column group (e.g. info_json) without
    clobbering another (e.g. generation_json)."""
    df = read_table(plot_dir, name, cols)
    rec = {c: row.get(c) for c in cols}
    if key_col in df.columns and len(df) and rec.get(key_col) in set(df[key_col]):
        mask = df[key_col] == rec[key_col]
        old = df.loc[mask].iloc[0]
        for c in cols:
            v = rec[c]
            if v is None or (not isinstance(v, str) and pd.isna(v)):
                rec[c] = old[c]
        # column-wise assignment: a whole-row object-Series setitem does not
        # coerce per-column dtypes on pandas 3 (int64 col + NaN elsewhere)
        for c in cols:
            df.loc[mask, c] = rec[c]
    else:
        df = pd.concat([df, pd.DataFrame([rec])], ignore_index=True)
    return write_table(plot_dir, name, df, cols)


def append_elements(plot_dir: str, tree_uid: str, stage: str,
                    elements: list, branches: list, polylines: list) -> str:
    """Append (upsert) one stage's element rows for a tree. geometry_json
    carries the element's coordinates: branch base/tip record, or the stem
    polyline points, so the partition is self-sufficient for viewers."""
    rows = []
    for e in elements or []:
        uid = e["BRANCH_UID"]
        if uid.startswith("B") and uid[1:].isdigit():
            # element B{k:03d} is branches[k] (the records' branch_uid is
            # the full string form, not the B-number)
            k = int(uid[1:])
            geom = branches[k] if 0 <= k < len(branches or []) else {}
        else:
            k = int(uid[1:]) if uid[1:].isdigit() else 0
            geom = {"polyline": polylines[k]} if 0 <= k < len(polylines) else {}
        rows.append({
            "tree_uid": tree_uid, "stage": stage, "branch_uid": uid,
            "branch_order": int(e.get("BRANCH_ORDER", 0)),
            "length_m": float(e.get("BRANCH_LENGTH", 0.0)),
            "radius_m": float(e.get("BRANCH_RADIUS", 0.0)),
            "volume_m3": float(e.get("BRANCH_VOLUME", 0.0)),
            "source": e.get("SOURCE"),
            "destination_json": json.dumps(e.get("DESTINATION") or []),
            "geometry_json": json.dumps(geom),
        })
    df = read_table(plot_dir, ELEMENTS_TABLE, ELEMENT_COLS)
    if len(df):
        df = df[~((df["tree_uid"] == tree_uid) & (df["stage"] == stage))]
    df = pd.concat([df, pd.DataFrame(rows)], ignore_index=True)
    return write_table(plot_dir, ELEMENTS_TABLE, df, ELEMENT_COLS)


# ---------------------------------------------------------------------------
# recorders used by the pipeline stages
# ---------------------------------------------------------------------------

_SKEL_HEADER_KEYS = ["tree_uid", "plot_uid", "tree_id", "coordinate_frame",
                     "base_xy", "height_m", "base_radius_m", "fork",
                     "fork_height_m", "n_splits", "splits",
                     "min_canopy_height_m", "max_canopy_width_height_m",
                     "rotation_deg", "reflected"]


def _header(skeleton: dict) -> str:
    return json.dumps({k: skeleton[k] for k in _SKEL_HEADER_KEYS
                       if k in skeleton})


def record_tree_generation(plot_dir: str, generation: dict,
                           raw_skeleton: dict) -> None:
    """generate_trees.py, parquet mode: one trees.parquet row + the raw
    element rows, instead of <uid>_generation.json / <uid>_raw_skeleton.json."""
    g = generation
    row = {
        "tree_uid": str(g.get("tree_uid")),
        "plot_uid": str(g.get("plot_uid")),
        "tree_id": int(g.get("tree_id", 0)),
        "func_group": str(g.get("func_group", "")),
        "x": float(g.get("x", 0.0)), "y": float(g.get("y", 0.0)),
        "generation_json": json.dumps(g),
        "raw_header_json": _header(raw_skeleton),
    }
    upsert_row(plot_dir, TREES_TABLE, TREE_COLS, "tree_uid", row)
    append_elements(plot_dir, str(g.get("tree_uid")), "raw",
                    raw_skeleton.get("elements"),
                    raw_skeleton.get("branches"),
                    raw_skeleton.get("trunk", {}).get("polylines", []))


def record_trimmed_skeleton(plot_dir: str, trimmed_skeleton: dict) -> None:
    """assemble_plot.py, parquet mode: trimmed element rows + header, instead
    of <uid>_trimmed_skeleton.json."""
    uid = str(trimmed_skeleton.get("tree_uid"))
    upsert_row(plot_dir, TREES_TABLE, TREE_COLS, "tree_uid",
               {"tree_uid": uid, "plot_uid": str(trimmed_skeleton.get("plot_uid")),
                "trimmed_header_json": _header(trimmed_skeleton)})
    append_elements(plot_dir, uid, "trimmed",
                    trimmed_skeleton.get("elements"),
                    trimmed_skeleton.get("branches"),
                    trimmed_skeleton.get("trunk", {}).get("polylines", []))


def record_tree_info(plot_dir: str, tree_uid: str, info: dict) -> None:
    upsert_row(plot_dir, TREES_TABLE, TREE_COLS, "tree_uid",
               {"tree_uid": str(tree_uid), "info_json": json.dumps(info)})


def record_shrub_info(plot_dir: str, shrub_uid: str, plot_uid: str,
                      info: dict) -> None:
    upsert_row(plot_dir, SHRUBS_TABLE, SHRUB_COLS, "shrub_uid",
               {"shrub_uid": str(shrub_uid), "plot_uid": str(plot_uid),
                "info_json": json.dumps(info)})


def set_tree_cloud(plot_dir: str, tree_uid: str, rel_path: str | None) -> None:
    upsert_row(plot_dir, TREES_TABLE, TREE_COLS, "tree_uid",
               {"tree_uid": str(tree_uid), "tree_las_rel": rel_path})


def set_shrub_cloud(plot_dir: str, shrub_uid: str, rel_path: str | None) -> None:
    upsert_row(plot_dir, SHRUBS_TABLE, SHRUB_COLS, "shrub_uid",
               {"shrub_uid": str(shrub_uid), "shrub_las_rel": rel_path})


# ---------------------------------------------------------------------------
# readers (viewers / export)
# ---------------------------------------------------------------------------

def read_trees(plot_dir: str) -> pd.DataFrame:
    return read_table(plot_dir, TREES_TABLE, TREE_COLS)


def read_shrubs(plot_dir: str) -> pd.DataFrame:
    return read_table(plot_dir, SHRUBS_TABLE, SHRUB_COLS)


def read_elements(plot_dir: str, tree_uid: str | None = None,
                  stage: str | None = None) -> pd.DataFrame:
    df = read_table(plot_dir, ELEMENTS_TABLE, ELEMENT_COLS)
    if tree_uid is not None and len(df):
        df = df[df["tree_uid"] == str(tree_uid)]
    if stage is not None and len(df):
        df = df[df["stage"] == stage]
    return df.reset_index(drop=True)


def tree_row(plot_dir: str, tree_uid: str) -> dict:
    df = read_trees(plot_dir)
    if not len(df) or tree_uid not in set(df["tree_uid"]):
        raise KeyError(f"{plot_dir}: no tree row for {tree_uid!r}")
    return df[df["tree_uid"] == str(tree_uid)].iloc[0].to_dict()


def tree_id_map(plot_dir: str) -> dict:
    """{tree_uid: tree_id} from trees.parquet (parquet mode only)."""
    out = {}
    for _, r in read_trees(plot_dir).iterrows():
        if pd.notna(r.get("tree_id")):
            out[str(r["tree_uid"])] = int(r["tree_id"])
    return out


def trimmed_skeletons(plot_dir: str) -> dict:
    """{tree_id: trimmed skeleton dict} rebuilt from the partition (parquet
    mode only) — the dataset-mode equivalent of walking the per-tree
    trimmed-skeleton JSONs."""
    out = {}
    for uid, tid in tree_id_map(plot_dir).items():
        sk = skeleton_from_elements(plot_dir, uid, "trimmed")
        if sk.get("elements"):
            out[tid] = sk
    return out


def skeleton_from_elements(plot_dir: str, tree_uid: str,
                           stage: str = "trimmed") -> dict:
    """Rebuild a skeleton JSON dict from the parquet partition (the viewer
    shim): header fields from trees.parquet, elements + geometry from
    elements.parquet."""
    row = tree_row(plot_dir, tree_uid)
    header_key = "trimmed_header_json" if stage == "trimmed" else "raw_header_json"
    skel = json.loads(row.get(header_key) or "{}")
    skel.setdefault("tree_uid", str(tree_uid))
    el = read_elements(plot_dir, tree_uid, stage)
    elements, branches, polylines = [], [], []
    for _, r in el.iterrows():
        geom = json.loads(r["geometry_json"]) if pd.notna(r["geometry_json"]) else {}
        elements.append({"BRANCH_UID": r["branch_uid"],
                         "BRANCH_ORDER": int(r["branch_order"]),
                         "BRANCH_LENGTH": float(r["length_m"]),
                         "BRANCH_RADIUS": float(r["radius_m"]),
                         "BRANCH_VOLUME": float(r["volume_m3"]),
                         "SOURCE": r["source"] if pd.notna(r["source"]) else None,
                         "DESTINATION": json.loads(r["destination_json"])
                         if pd.notna(r["destination_json"]) else []})
        if "polyline" in geom:
            polylines.append(geom["polyline"])
        elif geom:
            branches.append({**geom, "branch_uid": r["branch_uid"],
                             "branch_order": int(r["branch_order"])})
    skel["elements"] = elements
    skel["branches"] = branches
    # rebuild trunk.segments (one per polyline, as the generator writes):
    # z_range + length_m per stem, branch_order from the T-elements
    order_of = {e["BRANCH_UID"]: e["BRANCH_ORDER"] for e in elements}
    segs = []
    for k, pl in enumerate(polylines):
        zs = [float(p[2]) for p in pl]
        length = 0.0
        for a, b in zip(pl, pl[1:]):
            length += ((float(b[0]) - float(a[0])) ** 2
                       + (float(b[1]) - float(a[1])) ** 2
                       + (float(b[2]) - float(a[2])) ** 2) ** 0.5
        segs.append({"z_range": [min(zs), max(zs)], "length_m": length,
                     "branch_order": int(order_of.get(f"T{k:02d}", 0))})
    skel["trunk"] = {"polylines": polylines, "segments": segs,
                     "n_segments": len(segs),
                     "total_length_m": sum(s["length_m"] for s in segs)}
    skel["n_branches"] = len(branches)
    return skel


def export_plot_json(plot_dir: str, out_dir: str | None = None) -> list:
    """Re-materialize the Section 8.2 JSON sidecars from the parquet
    partition (spot checks / debug mode). Returns the paths written."""
    import layout
    out_dir = out_dir or plot_dir
    plot_uid = os.path.basename(os.path.normpath(plot_dir))
    written = []
    trees = read_trees(plot_dir)
    for _, r in trees.iterrows():
        uid = str(r["tree_uid"])
        if pd.notna(r.get("generation_json")):
            p = layout.tree_path(out_dir, plot_uid, uid, "generation")
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w") as fh:
                json.dump(json.loads(r["generation_json"]), fh, indent=2)
            written.append(p)
        for stage, key in (("raw", "raw_skeleton"),
                           ("trimmed", "trimmed_skeleton")):
            skel = skeleton_from_elements(plot_dir, uid, stage)
            if skel.get("elements"):
                p = layout.tree_path(out_dir, plot_uid, uid, key)
                os.makedirs(os.path.dirname(p), exist_ok=True)
                with open(p, "w") as fh:
                    json.dump(skel, fh, indent=2)
                written.append(p)
        if pd.notna(r.get("info_json")):
            p = os.path.join(out_dir, "individual_trees",
                             f"{plot_uid}_{uid}", "textual",
                             f"{layout.tree_tag(plot_uid, uid)}_info.json")
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w") as fh:
                json.dump(json.loads(r["info_json"]), fh, indent=2)
            written.append(p)
    for _, r in read_shrubs(plot_dir).iterrows():
        uid = str(r["shrub_uid"])
        if pd.notna(r.get("info_json")):
            p = os.path.join(out_dir, "individual_shrubs",
                             f"{layout.shrub_tag(plot_uid, uid)}", "textual",
                             f"{layout.shrub_tag(plot_uid, uid)}_info.json")
            os.makedirs(os.path.dirname(p), exist_ok=True)
            with open(p, "w") as fh:
                json.dump(json.loads(r["info_json"]), fh, indent=2)
            written.append(p)
    return written
