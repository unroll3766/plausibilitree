"""Review-round regression suite (2026-11 review, items mined from
tests/CHECKLOG.md probes that were previously one-off scripts).

Run: conda run -n ssf python tests/test_review_round_regression.py

Fast, fixture-free checks for the three behaviors the review round fixed,
plus a contract audit of the committed demo (the only tracked plot):

  A. SHRUB PLACEMENT (W23, review item 6): circular plots seed shrubs
     only inside the plot disc; after the plot-boundary clip every shrub
     record keeps at least one point. The zero-point failure mode the
     reviewer found (bounding-square corner shrubs erased by the disc
     clip while their records persisted) is pinned by the invariants:
     centres inside the disc, and per-record survival >= 1 point.
  B. FORK-ORDER SPLIT RULE (W22, review items 4/5): at a split the
     daughter with the larger base radius keeps the parent order (ties:
     longer stem, then first-listed), the other is parent + 1; a branch
     is always its source stem's order + 1. Synthetic skeletons pin the
     rule where a fixture-tree draw cannot: radius-first dominance,
     order-independence of daughter listing, cascades, and the tie.
  C. COMMITTED DEMO CONTRACT: the tracked examples/plot_demo satisfies
     the current artifact contracts -- scene links all resolve, realised
     dbh_m present, shrub info free of dbh_m/voxel keys, no per-object
     deep_learning dirs (W32), only the understory plot cloud retained
     (W33), no *_normalized* anywhere, and VOL_SHRUB == the per-shrub info
     mesh sum. This section fails whenever the demo is regenerated with a
     contract-breaking state, which is its job (the W6/W16 rounds both
     shipped stale demos).
  D. STEM-MAP MASK RULES (W28): only branch-order-0 points enter the stem
     map mask, and a tree that splits below the DBH range (fork height <
     DBH_HT - STEM_SECTION) is excluded from the mask entirely. Unit
     probes pin fork_below_band's boundary semantics, polyline_orders'
     segment/element fallback, and the order-0 disc filter; a synthetic
     3-tree plot run through stem_map.build_stem_map pins the end-to-end
     behaviour (band 2 cells, bounding-box JSON; per-tree mask rasters are
     retired with W32).
  E. CHM MASK = FILLED CANOPY FOOTPRINT (W29): the canopy mask is generated
     from geometry like the stem map's — the filled 2D convex hull of each
     tree's foliage points, interior included — not from point occupancy.
     Unit probes pin rasterize_polygon (interior fill, degenerate fallback)
     and canopy_footprint_hull; a synthetic 3-tree plot run through
     canopy_map.build_canopy_map (+ restructure's instance mask) pins band 2,
     hull JSON footprints and taller-crown-wins overlap (per-tree mask
     rasters are retired with W32).
  F. PER-PLOT ENVIRONMENT DRAWS (W30): vary_env.py gives every plot in a
     batch its own env sidecar; shrub+grass cover is a joint draw with
     total T ~ U[min(BA/A,0.5), max(1-BA/A,0.5)] split uniformly, so the two
     covers sum to T. Unit probes pin the bounds/sum/clamp and per-plot seed
     determinism; a two-plot e2e pins the output layout (copied tables +
     report sidecars + sidecars + manifest) and that run_pipeline picks the
     sidecars up.
  L. HELIOS++ SCAN STAGE (W8, voxelized-cloud path): survey/scene XML shape
     against the v2.2.2 XSDs, xyz export row count, export-only mode without
     a binary, the scene-JSON helios block, run_pipeline --helios wiring
     (dry-run), and — when a helios binary is resolvable — a real mini
     simulation pinned to seed + -j 1 (bit-deterministic).

Exit 0 = all checks passed.
"""
from __future__ import annotations

import argparse
import glob
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)

import numpy as np

import sst_generator
import vegetation as veg

DEMO = os.path.join(REPO, "examples")
DEMO_PLOT = os.path.join(DEMO, "plot_demo")

fails = []


def check(name, cond, msg=""):
    print(f"  {'PASS' if cond else 'FAIL'}  {name}"
          f"{('  :: ' + msg) if (msg and not cond) else ''}")
    if not cond:
        fails.append(name)


# ---------------------------------------------------------------------------
# A. shrub placement inside the plot footprint (review item 6, item W23),
#    promoted from the 2026-11 diagnostic repro
# ---------------------------------------------------------------------------

def check_shrub_placement(keep: bool = False):
    print("== A. shrub placement (W23: shrubs inside the plot footprint) ==")
    r = 8.0
    bounds = (-r, r, -r, r)

    pts, ids, centers, widths, geom = veg.gen_shrub_layer(
        bounds, 2.0, 1.0, (0.4, 1.8), (0.8, 1.6),
        tree_positions=np.empty((0, 2)), tree_canopy_r=np.empty(0),
        points_per_shrub=60, seed=42,
        plot_shape="circle", plot_radius=r)
    # the spec (3.4) constraints the candidate CELLS to the disc; the
    # shrub centre then jitters within its cell (jitter_frac 0.4 x 2 m),
    # so a rim shrub's centre may exceed the disc by up to that bound
    jitter_bound = 0.4 * 2.0
    dists = np.hypot(centers[:, 0], centers[:, 1])
    check("circle: every shrub centre within the cell jitter of the disc",
          bool(np.all(dists <= r + jitter_bound + 1e-9)),
          f"max centre dist {dists.max():.2f} m vs r {r}")

    # the plot-boundary clip the pipeline applies (understory's disc rule)
    inside = (pts[:, 0] ** 2 + pts[:, 1] ** 2) <= r ** 2
    alive = set(int(s) for s in np.unique(ids[inside]))
    survivors_ok = all(sid in alive for sid in geom)
    check("circle: every record retains >= 1 point after the disc clip",
          survivors_ok and len(geom) > 0,
          f"{len(geom)} records, {len(alive)} alive after clip")
    check("circle: corners of the bounding square carry no shrub",
          not any(abs(c).max() > r for c in centers))

    # unshaped callers keep the bounding-square behaviour (no disc filter)
    pts2, ids2, centers2, widths2, geom2 = veg.gen_shrub_layer(
        bounds, 2.0, 1.0, (0.4, 1.8), (0.8, 1.6),
        tree_positions=np.empty((0, 2)), tree_canopy_r=np.empty(0),
        points_per_shrub=2, seed=42)
    n_square_cells = 8 * 8        # cell 2.0 over bounds (-8, 8)
    check("default (unshaped): bounding-square grid kept, seeded as before",
          len(geom2) == n_square_cells, f"{len(geom2)} shrubs")

    pts3, ids3, centers3, widths3, geom3 = veg.gen_shrub_layer(
        bounds, 2.0, 0.0, (0.4, 1.8), (0.8, 1.6),
        tree_positions=np.empty((0, 2)), tree_canopy_r=np.empty(0),
        points_per_shrub=2, seed=42, plot_shape="circle", plot_radius=r)
    check("circle: cover 0 places nothing", len(geom3) == 0 and len(pts3) == 0)


# ---------------------------------------------------------------------------
# B. fork-order split rule (review items 4/5, item W22)
# ---------------------------------------------------------------------------

def _skel(segments, split_parents, branches, base_radius=0.30, height=30.0):
    """Minimal skeleton for sst_generator.element_graph.

    segments/d: ((z0, z1), length) pairs; split_parents: the parent
    polyline index of each split, in split order (split k's daughters are
    stems 2k+1 and 2k+2); branches: (stem_index, length, radius).
    """
    return {
        "base_radius_m": base_radius, "height_m": height,
        "trunk": {"segments": [{"z_range": [z0, z1], "length_m": length}
                               for (z0, z1), length in segments],
                  # element_graph reads only segments via this dict shape
                  "polylines": []},
        "splits": [{"split_index": k, "parent_polyline": p, "height_m": 0.0}
                   for k, p in enumerate(split_parents)],
        "branches": [{"stem_index": i, "length_m": length, "radius_m": radius}
                     for i, length, radius in branches],
    }


def _orders(skel):
    els = sst_generator.element_graph(skel)
    return {e["BRANCH_UID"]: e["BRANCH_ORDER"] for e in els}


def check_split_rule(keep: bool = False):
    print("== B. fork-order split rule (W22) ==")

    # single stem, no splits: all stems order 0; branches are 1
    sk = _skel([((0.0, 30.0), 20.0)], [], [(0, 3.0, 0.05), (0, 2.0, 0.04)])
    o = _orders(sk)
    check("no splits: main stem order 0, its branches order 1",
          o["T00"] == 0 and o["B000"] == 1 and o["B001"] == 1, str(o))

    # one split, both daughters at the same base height (equal taper
    # radius -- SST's real case): the longer daughter keeps 0
    sk = _skel([((0.0, 15.0), 12.0), ((15.0, 30.0), 10.0),
                ((15.0, 28.0), 4.0), ((15.0, 26.0), 5.0)],
               [0], [(1, 3.0, 0.05), (2, 3.0, 0.05)])
    o = _orders(sk)
    check("tie on radius: longer daughter keeps the parent order",
          o["T00"] == 0 and o["T01"] == 0 and o["T02"] == 1, str(o))
    check("branch orders follow their stems (parent + 1)",
          o["B000"] == 1 and o["B001"] == 2, str(o))

    # lengths equal too: first-listed daughter keeps the parent order
    sk = _skel([((0.0, 15.0), 12.0), ((15.0, 30.0), 8.0),
                ((15.0, 30.0), 8.0), ((15.0, 20.0), 6.0)],
               [0], [])
    o = _orders(sk)
    check("full tie: first-listed daughter keeps the parent order",
          o["T01"] == 0 and o["T02"] == 1, str(o))

    # radius decides before length: the shorter-but-thicker daughter
    # (lower base height -> larger taper radius) keeps 0. Radii: T01 at
    # z=15 -> 0.15 vs T02 at z=10 -> 0.20
    sk = _skel([((0.0, 15.0), 12.0), ((15.0, 29.0), 10.0),
                ((10.0, 30.0), 3.0)], [0], [])
    o = _orders(sk)
    check("radius dominates: thicker, shorter daughter keeps order 0",
          o["T00"] == 0 and o["T02"] == 0 and o["T01"] == 1, str(o))

    # cascading splits on the SUBORDINATE line grow the order: the main
    # stem splits into T01 (longer, keeps 0) and T02 (order 1); T02 then
    # splits into T03 (longer, keeps 1) and T04 (order 2); branches on
    # T03/T04 get 2/3 -- how the demo hardwoods reach order 3
    sk = _skel([((0.0, 12.0), 10.0), ((12.0, 30.0), 9.0),
                ((12.0, 26.0), 5.0), ((20.0, 30.0), 3.0),
                ((20.0, 28.0), 2.0)],
               [0, 2], [(3, 1.0, 0.04), (4, 1.0, 0.04)])
    o = _orders(sk)
    check("cascade: dominant line keeps 0, subordinate chain +1 per split",
          (o["T00"], o["T01"], o["T02"], o["T03"], o["T04"])
          == (0, 0, 1, 1, 2), str(o))
    check("cascade: branch orders are stem order + 1 (up to 3)",
          o["B000"] == 2 and o["B001"] == 3, str(o))

    els = sst_generator.element_graph(_skel(
        [((0.0, 12.0), 10.0), ((12.0, 30.0), 9.0), ((12.0, 26.0), 5.0),
         ((20.0, 30.0), 3.0), ((20.0, 28.0), 2.0)], [0, 2],
        [(3, 1.0, 0.04)]))
    check("element orders stay within the soft limit [0, 5], never -1 "
          "(-1 marks a point on no branch)",
          all(0 <= e["BRANCH_ORDER"] <= 5 for e in els), str(sorted(
              {e["BRANCH_ORDER"] for e in els})))


# ---------------------------------------------------------------------------
# C. committed demo contract (examples/plot_demo is tracked)
# ---------------------------------------------------------------------------

def _scene_links(d):
    for k, v in d.items():
        if isinstance(v, str) and v.endswith((".laz", ".las", ".json",
                                            ".tif", ".asc")):
            yield k, v
        elif isinstance(v, dict):
            yield from _scene_links(v)


def check_demo_contract(keep: bool = False):
    print("== C. committed demo contract (examples/plot_demo) ==")
    have_demo = os.path.isdir(DEMO_PLOT)
    if not have_demo:
        check("committed demo present", False, DEMO_PLOT)
        return

    # every scene link resolves (links are relative to the plot dir's
    # parent, i.e. examples/)
    bad, n = [], 0
    for scene_path in glob.glob(os.path.join(DEMO_PLOT, "**", "*_scene.json"),
                                recursive=True):
        scene = json.load(open(scene_path))
        for k, v in _scene_links(scene):
            n += 1
            if not os.path.exists(os.path.join(DEMO, v)):
                bad.append((os.path.basename(scene_path), k, v))
    check(f"every scene link resolves ({n} links)", bad == [], str(bad[:3]))

    # retired artifacts really gone from the tracked demo
    norm = glob.glob(os.path.join(DEMO_PLOT, "**", "*_normalized*"),
                     recursive=True)
    check("no *_normalized* artifact in the demo", norm == [], str(norm[:2]))
    obj_dl = glob.glob(os.path.join(DEMO_PLOT, "individual_*", "*",
                                    "deep_learning"), recursive=True)
    check("no per-tree/per-shrub deep_learning dir in the demo (W32)",
          obj_dl == [], str(obj_dl[:2]))
    check("plot-level deep_learning stays in the demo",
          os.path.isdir(os.path.join(DEMO_PLOT, "plot_placement",
                                    "deep_learning")))
    dlas = sorted(os.listdir(os.path.join(DEMO_PLOT, "plot_placement", "las")))
    check("demo retains only the understory cloud (W33)",
          dlas == ["plot_demo_understory.laz"], str(dlas))
    scene0 = json.load(open(glob.glob(os.path.join(
        DEMO_PLOT, "plot_placement", "textual", "*_scene.json"))[0]))
    pf0 = scene0.get("plot_files", {})
    check("demo scene links only the surviving cloud",
          sorted(k for k in pf0 if k.endswith("_las")) == ["understory_las"],
          str([k for k in pf0 if k.endswith("_las")]))
    for block in ("stem_map", "canopy_map"):
        check(f"demo scene {block} source_cloud re-pointed at the survivor",
              scene0.get(block, {}).get("source_cloud") == pf0.get("understory_las"),
              str(scene0.get(block, {}).get("source_cloud")))

    # realised DBH present on every generation record (review item 9)
    gen = sorted(glob.glob(os.path.join(DEMO_PLOT, "individual_trees", "*",
                                        "textual", "*_generation.json")))
    check("every generation record carries realised dbh_m (item 9)",
          len(gen) > 0 and all("dbh_m" in json.load(open(g))["realised"]
                               for g in gen))

    # shrub info schema (review item 7): no dbh_m, no voxel key
    infos = sorted(glob.glob(os.path.join(DEMO_PLOT, "individual_shrubs",
                                          "*", "textual", "*_info.json")))
    ok_keys = all(
        "dbh_m" not in (d := json.load(open(f)))["shrub_characteristics"]
        and set(d["shrub_characteristics"]["volume_m3"]) == {"primitive",
                                                             "mesh"}
        and d["meta"]["bounding_box"] is not None
        and d["neighborhood"] is not None
        for f in infos)
    check("every shrub info: no dbh_m, primitive+mesh only, bbox+hood set",
          len(infos) > 0 and ok_keys)

    # VOL_SHRUB epoch: plot info sums the per-shrub info mesh volumes
    pi = json.load(open(glob.glob(os.path.join(
        DEMO_PLOT, "plot_placement", "textual", "*_info.json"))[0]))
    mesh = sum(json.load(open(f))["shrub_characteristics"]["volume_m3"]["mesh"]
               for f in infos)
    check("VOL_SHRUB == sum of per-shrub info mesh volumes",
          abs(pi["VOL_SHRUB"] - mesh) < 1e-9,
          f"{pi['VOL_SHRUB']} vs {mesh}")
    check("plot info carries no canopy hull key (item 10)",
          "canopy" not in pi)
    tree_infos = sorted(glob.glob(os.path.join(DEMO_PLOT, "individual_trees",
                                               "*", "textual", "*_info.json")))
    check("tree info canopy = crown axes only (item 10)",
          all(sorted(json.load(open(f))["canopy"]) == ["major_axis",
                                                       "minor_axis"]
              for f in tree_infos))


# ---------------------------------------------------------------------------
# D. stem-map mask rules (W28): order-0 only + below-band-fork exclusion
# ---------------------------------------------------------------------------

def _w28_skel(tree_id, base_xy, polylines, orders, splits, h=10.0, r=0.15):
    """Minimal trimmed-style skeleton: polylines as (N,3) lists, per-segment
    branch_order, and a split log with height_m entries."""
    segs = []
    for pl, o in zip(polylines, orders):
        arr = np.asarray(pl, dtype=float)
        segs.append({"z_range": [float(arr[:, 2].min()), float(arr[:, 2].max())],
                     "length_m": float(np.linalg.norm(np.diff(arr, axis=0),
                                                      axis=1).sum()),
                     "branch_order": int(o)})
    return {
        "tree_id": int(tree_id),
        "base_xy": [float(base_xy[0]), float(base_xy[1])],
        "height_m": float(h), "base_radius_m": float(r),
        "fork": 2 if splits else 1, "n_splits": len(splits),
        "splits": splits,
        "trunk": {"polylines": [[list(p) for p in pl] for pl in polylines],
                  "segments": segs},
        "branches": [], "n_branches": 0,
        "elements": [],
    }


def check_stem_mask_rules(keep: bool = False):
    print("== D. stem-map mask rules (W28) ==")
    import shutil
    import tempfile
    import rasterio
    import stem_map as sm
    from las import export_canonical_las

    z_lo = sm.BREAST_HEIGHT_M - sm.STEM_SECTION      # 1.12
    z_hi = sm.BREAST_HEIGHT_M + sm.STEM_SECTION      # 1.62

    # --- unit: fork_below_band (a tree is excluded iff a fork lies strictly
    # below the bottom of the DBH band) ---
    def _sp(h):
        return [{"split_index": 0, "parent_polyline": 0, "height_m": float(h)}]
    check("fork_below_band: split at 0.5 m (< 1.12) is below the band",
          sm.fork_below_band(_w28_skel(1, (0, 0), [[[0, 0, 0], [0, 0, 10]]],
                                      [0], _sp(0.5)), z_lo) == 0.5)
    check("fork_below_band: split exactly at z_lo is NOT below (boundary)",
          sm.fork_below_band(_w28_skel(1, (0, 0), [[[0, 0, 0], [0, 0, 10]]],
                                      [0], _sp(z_lo)), z_lo) is None)
    check("fork_below_band: split within the band (1.3 m) is NOT below",
          sm.fork_below_band(_w28_skel(1, (0, 0), [[[0, 0, 0], [0, 0, 10]]],
                                      [0], _sp(1.3)), z_lo) is None)
    check("fork_below_band: no splits -> None",
          sm.fork_below_band(_w28_skel(1, (0, 0), [[[0, 0, 0], [0, 0, 10]]],
                                      [0], []), z_lo) is None)
    two = [{"split_index": 0, "parent_polyline": 0, "height_m": 5.0},
           {"split_index": 1, "parent_polyline": 2, "height_m": 0.8}]
    check("fork_below_band: lowest below-band split wins",
          sm.fork_below_band(_w28_skel(1, (0, 0), [[[0, 0, 0], [0, 0, 10]]],
                                      [0], two), z_lo) == 0.8)

    # --- unit: polyline_orders (segments first, element graph fallback) ---
    sk = _w28_skel(1, (0, 0), [[[0, 0, 0], [0, 0, 5]],
                               [[0, 0, 5], [0.1, 0, 10]],
                               [[0, 0, 5], [-0.1, 0, 8]]], [0, 0, 1],
                   _sp(5.0))
    check("polyline_orders reads per-segment branch_order",
          sm.polyline_orders(sk) == [0, 0, 1])
    sk_no_seg_order = json.loads(json.dumps(sk))
    for s in sk_no_seg_order["trunk"]["segments"]:
        s.pop("branch_order")
    sk_no_seg_order["elements"] = [
        {"BRANCH_UID": "T00", "BRANCH_ORDER": 0},
        {"BRANCH_UID": "T01", "BRANCH_ORDER": 0},
        {"BRANCH_UID": "T02", "BRANCH_ORDER": 1},
        {"BRANCH_UID": "B000", "BRANCH_ORDER": 1}]
    check("polyline_orders falls back to the T{i} element graph",
          sm.polyline_orders(sk_no_seg_order) == [0, 0, 1])
    sk_bare = json.loads(json.dumps(sk_no_seg_order))
    sk_bare["elements"] = []
    check("polyline_orders defaults to 0 with no order info anywhere",
          sm.polyline_orders(sk_bare) == [0, 0, 0])

    # --- unit: stem_discs_in_band honours the order-0 filter ---
    sk2 = _w28_skel(2, (0, 0), [[[0, 0, 0], [0, 0, 10]],
                                [[0, 0, 0.5], [1.0, 0, 10]]], [0, 1], _sp(0.5))
    n_all = len(sm.stem_discs_in_band(sk2, z_lo, z_hi))
    n_o0 = len(sm.stem_discs_in_band(sk2, z_lo, z_hi,
                                     orders=sm.polyline_orders(sk2)))
    check("stem_discs_in_band: order-0 filter drops the order-1 polyline's discs",
          n_all == 2 * n_o0 and n_o0 > 0, f"all={n_all} order0={n_o0}")

    # --- end-to-end on a synthetic 3-tree flat plot ---
    # tree 1: single stem (in mask); tree 2: fork at 0.5 m (below the band ->
    # excluded); tree 3: fork at 1.3 m (within the band -> kept, but only its
    # order-0 polylines may mask)
    tmp = tempfile.mkdtemp(prefix="w28_stem_")
    try:
        plot_uid = "plot_w28"
        csv_path = os.path.join(tmp, f"{plot_uid}.csv")
        with open(csv_path, "w") as f:
            f.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\n"
                    "001,0.0,0.0,0.3,10.0,HW\n"
                    "002,5.0,0.0,0.3,10.0,HW\n"
                    "003,0.0,5.0,0.3,10.0,HW\n")
        plot_dir = os.path.join(tmp, plot_uid)
        place = os.path.join(plot_dir, "plot_placement")
        trees_dir = os.path.join(plot_dir, "individual_trees")
        os.makedirs(place, exist_ok=True)

        pts = np.array([
            [0.00, 0.0, 1.20],   # tree 1, order 0 -> masks
            [0.12, 0.0, 1.30],   # tree 1, branch_code 2 -> must NOT mask
            [5.00, 0.0, 1.30],   # tree 2 (excluded) -> must NOT mask
            [0.00, 5.0, 1.20],   # tree 3, order 0 -> masks
            [9.00, 9.0, 1.30],   # ground -> never masks
        ])
        export_canonical_las(
            os.path.join(place, f"{plot_uid}_raw.laz"), pts,
            {"tree_id": np.array([1, 1, 2, 3, 0], dtype=np.int32),
             "semantic_code": np.array([1, 2, 1, 1, 0], dtype=np.int8),
             "branch_code": np.array([1, 2, 1, 1, 0], dtype=np.int8)},
            level="plot")

        skels = {
            1: _w28_skel(1, (0, 0), [[[0, 0, 0], [0, 0, 10]]], [0], []),
            2: _w28_skel(2, (5, 0), [[[5, 0, 0], [5, 0, 0.5]],
                                     [[5, 0, 0.5], [5.1, 0, 10]],
                                     [[5, 0, 0.5], [4.9, 0, 8]]], [0, 0, 1],
                         _sp(0.5)),
            3: _w28_skel(3, (0, 5), [[[0, 5, 0], [0, 5, 1.3]],
                                     [[0, 5, 1.3], [0.1, 5, 10]],
                                     [[0, 5, 1.3], [-2.0, 5, 4.0]]], [0, 0, 1],
                         _sp(1.3)),
        }
        for tid, skel in skels.items():
            uid = f"{tid:03d}"
            d = os.path.join(trees_dir, f"{plot_uid}_{uid}", "textual")
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, f"{plot_uid}_{uid}_trimmed_skeleton.json"),
                      "w") as f:
                json.dump(skel, f)

        meta = sm.build_stem_map(csv_path, plot_dir=plot_dir, verbose=False)

        bbox_doc = json.load(open(os.path.join(
            place, f"{plot_uid}_raw_placement_stem_map_bounding_boxes.json")))
        check("e2e: below-band-fork tree is excluded, others get boxes",
              [b["tree_id"] for b in bbox_doc["boxes"]] == [1, 3]
              and [e["tree_id"] for e in bbox_doc["excluded_trees"]] == [2]
              and bbox_doc["excluded_trees"][0]["lowest_fork_below_band_m"] == 0.5,
              str(bbox_doc.get("excluded_trees")))
        check("e2e: scene meta records the exclusion",
              meta["n_trees_excluded"] == 1 and meta["n_trees_with_stem"] == 2)

        # band 2 == cells holding a branch_code==1 point of a non-excluded tree
        with rasterio.open(os.path.join(
                place, f"{plot_uid}_raw_placement_stem_map.tif")) as src:
            b1, b2 = src.read(1), src.read(2)
            t = src.transform
        cell = float(t.a); x0 = float(t.c); y1 = float(t.f)
        grid = sm.RasterGrid(x0, y1 - b1.shape[0] * cell,
                             x0 + b1.shape[1] * cell, y1, cell)
        tid = np.array([1, 1, 2, 3, 0])
        code = np.array([1, 2, 1, 1, 0])
        sel = ((pts[:, 2] >= z_lo) & (pts[:, 2] <= z_hi)
               & (tid != 0) & (code == 1) & (tid != 2))
        exp = (grid.counts(pts[sel, 0], pts[sel, 1]) > 0).astype(np.uint16)
        check("e2e: band 2 masks exactly the order-0 points of non-excluded trees",
              np.array_equal(exp, b2) and int((b2 > 0).sum()) == 2,
              f"cells={int((b2 > 0).sum())} expected={int((exp > 0).sum())}")
        check("e2e: band 2 is still binary and implies band-1 support",
              set(np.unique(b2).tolist()) <= {0, 1}
              and not np.any((b2 > 0) & (b1 <= 0)))

        # per-tree crops/masks are not written anymore (W32); the plot-level
        # bbox JSON still records boxes only for non-excluded trees
        per_tree_tifs = glob.glob(os.path.join(
            trees_dir, f"{plot_uid}_tree_*_*.tif"))
        check("e2e: no per-tree stem map rasters written (W32)",
              per_tree_tifs == [], str(per_tree_tifs[:2]))
        check("e2e: stem bbox boxes exist only for non-excluded trees",
              {b["tree_id"] for b in bbox_doc["boxes"]} == {1, 3},
              str([b["tree_id"] for b in bbox_doc["boxes"]]))

        # the order-0 disc filter is load-bearing for the plot mask too:
        # tree 3's order-1 fork daughter veers to x=-2 m and must not
        # contribute band-2 cells
        box3 = next(b for b in bbox_doc["boxes"] if b["tree_id"] == 3)
        discs_o0 = sm.stem_discs_in_band(skels[3], z_lo, z_hi,
                                        orders=sm.polyline_orders(skels[3]))
        discs_all = sm.stem_discs_in_band(skels[3], z_lo, z_hi)
        check("e2e: box n_discs counts order-0 discs only",
              box3["n_discs"] == len(discs_o0) < len(discs_all))
        full_o0 = grid.rasterize_discs(discs_o0)
        full_all = grid.rasterize_discs(discs_all)
        check("e2e: order-1 fork daughter would add disc cells (filter is load-bearing)",
              int((full_all > 0).sum()) > int((full_o0 > 0).sum()))
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


def check_chm_mask_rules(keep: bool = False):
    print("== E. CHM mask = filled canopy footprint (W29) ==")
    import shutil
    import tempfile
    import rasterio
    import canopy_map as cm
    import stem_map as sm
    from las import export_canonical_las

    # --- unit: RasterGrid.rasterize_polygon fills the interior ---
    g = sm.RasterGrid(0.0, 0.0, 1.0, 1.0, 0.05)     # 20x20 cells over [0,1]^2
    square = np.array([[0.1, 0.1], [0.9, 0.1], [0.9, 0.9], [0.1, 0.9]])
    m = g.rasterize_polygon(square)
    ccol, crow = g.to_pixel([0.5], [0.5])
    ocol, orow = g.to_pixel([0.02], [0.02])
    ccol, crow = int(ccol[0]), int(crow[0])
    ocol, orow = int(ocol[0]), int(orow[0])
    check("rasterize_polygon fills the interior cell (centre of the square)",
          m[crow, ccol] == 1)
    check("rasterize_polygon leaves outside cells 0", m[orow, ocol] == 0)
    deg = g.rasterize_polygon(np.array([[0.2, 0.2], [0.8, 0.8]]))
    d1 = g.to_pixel([0.2], [0.2]); d2 = g.to_pixel([0.8], [0.8])
    d1 = (int(d1[0][0]), int(d1[1][0])); d2 = (int(d2[0][0]), int(d2[1][0]))
    check("rasterize_polygon degenerate (<3 verts): vertex cells only",
          int(deg.sum()) == 2 and deg[d1[1], d1[0]] == 1 and deg[d2[1], d2[0]] == 1)

    # --- unit: canopy_footprint_hull ---
    check("canopy_footprint_hull: square -> 4 vertices",
          len(cm.canopy_footprint_hull(square)) == 4)
    check("canopy_footprint_hull: collinear -> None (fallback)",
          cm.canopy_footprint_hull(np.array([[0.0, 0.0], [1.0, 1.0],
                                             [2.0, 2.0]])) is None)
    check("canopy_footprint_hull: <3 points -> None",
          cm.canopy_footprint_hull(np.array([[0.0, 0.0], [1.0, 0.0]])) is None)

    # --- end-to-end on a synthetic 3-tree flat plot ---
    # tree 1: foliage on a 1 m square's corners at z=8 (interior empty);
    # tree 2: three collinear foliage points (degenerate hull -> point cells);
    # tree 3: foliage on a 0.8 m square at z=12, overlapping tree 1 (taller).
    tmp = tempfile.mkdtemp(prefix="w29_chm_")
    try:
        plot_uid = "plot_w29"
        csv_path = os.path.join(tmp, f"{plot_uid}.csv")
        with open(csv_path, "w") as f:
            f.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\n"
                    "001,0.0,0.0,0.3,10.0,HW\n"
                    "002,6.0,0.0,0.2,6.0,HW\n"
                    "003,0.0,0.0,0.3,12.0,HW\n")
        plot_dir = os.path.join(tmp, plot_uid)
        place = os.path.join(plot_dir, "plot_placement")
        os.makedirs(place, exist_ok=True)

        pts = np.array([
            # tree 1 corners (z=8) + one trunk point away from the centre cell
            [-0.5, -0.5, 8.0], [0.5, -0.5, 8.0], [0.5, 0.5, 8.0], [-0.5, 0.5, 8.0],
            [0.3, 0.3, 1.0],
            # tree 2: collinear foliage
            [5.0, 0.0, 3.0], [6.0, 0.0, 3.0], [7.0, 0.0, 3.0],
            # tree 3 corners (z=12), inside tree 1's square
            [-0.4, -0.4, 12.0], [0.4, -0.4, 12.0], [0.4, 0.4, 12.0], [-0.4, 0.4, 12.0],
        ])
        sem = np.array([3, 3, 3, 3, 1, 3, 3, 3, 3, 3, 3, 3], dtype=np.int8)
        tid = np.array([1, 1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 3], dtype=np.int32)
        code = np.where(sem == 3, 2, 1).astype(np.int8)
        export_canonical_las(os.path.join(place, f"{plot_uid}_raw.laz"), pts,
                             {"tree_id": tid, "semantic_code": sem,
                              "branch_code": code}, level="plot")

        cm.build_canopy_map(csv_path, plot_dir=plot_dir, verbose=False)

        feat_path = os.path.join(place, f"{plot_uid}_raw_placement_canopy_map.tif")
        with rasterio.open(feat_path) as src:
            b1, b2 = src.read(1), src.read(2)
            tr = src.transform
        cell = float(tr.a); x0 = float(tr.c); y1 = float(tr.f)
        grid = sm.RasterGrid(x0, y1 - b1.shape[0] * cell,
                             x0 + b1.shape[1] * cell, y1, cell)

        # interior cell of tree 1's square with NO point in it: band 2 fills it
        icol, irow = grid.to_pixel([0.0], [0.0])
        icol, irow = int(icol[0]), int(irow[0])
        check("e2e: band 2 fills a canopy-interior cell that holds no point",
              int(b2[irow, icol]) == 1 and int(b1[irow, icol]) == 0,
              f"b2={b2[irow, icol]} b1={b1[irow, icol]}")
        for wx, wy in ((-0.5, -0.5), (0.5, 0.5), (-0.4, 0.4)):
            cc, rr = grid.to_pixel([wx], [wy])
            cc, rr = int(cc[0]), int(rr[0])
            check(f"e2e: band 2 covers foliage corner ({wx},{wy})",
                  int(b2[rr, cc]) == 1)
        # tree 2's midpoint is NOT filled (degenerate hull -> point cells only)
        mcol, mrow = grid.to_pixel([5.5], [0.0])
        mcol, mrow = int(mcol[0]), int(mrow[0])
        check("e2e: degenerate-hull tree fills point cells only (midpoint empty)",
              int(b2[mrow, mcol]) == 0)
        for wx in (5.0, 6.0, 7.0):
            cc, rr = grid.to_pixel([wx], [0.0])
            cc, rr = int(cc[0]), int(rr[0])
            check(f"e2e: tree 2 point cell ({wx},0) set", int(b2[rr, cc]) == 1)

        # per-tree canopy masks are not written anymore (W32); the plot band 2
        # already pins the filled-footprint rule per tree (interior filled for
        # hull trees, point cells only for the degenerate one, checked above)
        trees_dir = os.path.join(plot_dir, "individual_trees")
        per_tree_tifs = glob.glob(os.path.join(
            trees_dir, f"{plot_uid}_tree_*_*.tif"))
        check("e2e: no per-tree canopy map rasters written (W32)",
              per_tree_tifs == [], str(per_tree_tifs[:2]))

        # hull JSON carries the footprint used for the mask
        hull_doc = json.load(open(os.path.join(
            place, f"{plot_uid}_raw_placement_canopy_convex_hull.json")))
        fp_by_tree = {h["tree_id"]: h for h in hull_doc["hulls"]}
        check("e2e: hull JSON records the 2D footprint per tree",
              len(fp_by_tree[1]["footprint_xy"]) == 4
              and fp_by_tree[1]["footprint_degenerate"] is False
              and fp_by_tree[2]["footprint_degenerate"] is True
              and fp_by_tree[2]["footprint_xy"] == [])

        # plot instance label: filled footprints, taller crown wins overlaps
        import restructure as rst
        pts5 = np.column_stack([pts, sem.astype(float), tid.astype(float)])
        lab, _ = rst._canopy_instance_mask(feat_path, pts5, anchor=None)
        cc, rr = grid.to_pixel([0.0], [0.0])
        cc, rr = int(cc[0]), int(rr[0])
        check("e2e: instance label fills the interior cell, taller tree 3 wins "
              "the overlap", int(lab[rr, cc]) == 3, str(int(lab[rr, cc])))
        oc, orr = grid.to_pixel([0.45], [0.45])   # inside tree 1, outside tree 3
        oc, orr = int(oc[0]), int(orr[0])
        check("e2e: instance label gives tree 1 the non-overlapping footprint",
              int(lab[orr, oc]) == 1, str(int(lab[orr, oc])))
        mc, mr = grid.to_pixel([6.0], [0.0])
        mc, mr = int(mc[0]), int(mr[0])
        check("e2e: instance label marks tree 2's point cell",
              int(lab[mr, mc]) == 2)
        mcol2, mrow2 = grid.to_pixel([5.5], [0.0])
        mcol2, mrow2 = int(mcol2[0]), int(mrow2[0])
        check("e2e: instance label leaves tree 2's midpoint empty",
              int(lab[mrow2, mcol2]) == 0)
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


def check_vary_env(keep: bool = False):
    print("== F. per-plot environment draws (W30) ==")
    import shutil
    import tempfile
    import numpy as np
    import replicate
    import tree_list
    import vary_env

    # --- unit: joint cover draw honours the BA/A bound, sums exactly ---
    for ba_frac in (0.0, 0.01, 0.3, 0.5, 0.7):
        rng = np.random.default_rng(1234)
        lo = min(ba_frac, 0.5)
        hi = max(1.0 - ba_frac, 0.5)
        for _ in range(50):
            patch, rec = vary_env.joint_cover_draw(rng, ba_frac)
            t = rec["cover_total"]
            check_ok = (lo - 1e-9 <= t <= hi + 1e-9
                        and abs(patch["shrub_cover"] + patch["grass_cover"] - t)
                        < 1e-9
                        and 0.0 <= patch["shrub_cover"] <= 1.0
                        and 0.0 <= patch["grass_cover"] <= 1.0
                        and rec["cover_bounds"] == [round(lo, 6), round(hi, 6)])
            if not check_ok:
                check(f"joint_cover_draw bounds/sum at BA/A={ba_frac}", False,
                      str(rec))
                break
        else:
            check(f"joint_cover_draw: 50 draws within bounds, covers sum to T, "
                  f"BA/A={ba_frac} (bounds [{lo}, {hi}])", True)

    # --- unit: per-plot seed is deterministic and order-independent ---
    check("per_plot_seed stable for same seed+uid",
          vary_env.per_plot_seed(7, "plot_a") == vary_env.per_plot_seed(7, "plot_a"))
    check("per_plot_seed differs across uids and seeds",
          len({vary_env.per_plot_seed(7, "plot_a"), vary_env.per_plot_seed(7, "plot_b"),
               vary_env.per_plot_seed(8, "plot_a")}) == 3)
    env1, _ = vary_env.draw_plot_env(np.random.default_rng(vary_env.per_plot_seed(7, "p")),
                                     dict(replicate.DEFAULT_RANGES), 0.01)
    env2, _ = vary_env.draw_plot_env(np.random.default_rng(vary_env.per_plot_seed(7, "p")),
                                     dict(replicate.DEFAULT_RANGES), 0.01)
    check("same seed+uid -> identical env draw", env1 == env2)
    check("env draw keys are exactly the run_pipeline ENV_KEYS (no dtm)",
          set(env1) <= set(replicate.ENV_KEYS) - {"dtm"}, str(sorted(env1)))

    # --- e2e: two CSV plots + report sidecars -> copied batch with sidecars ---
    tmp = tempfile.mkdtemp(prefix="w30_vary_")
    try:
        src = os.path.join(tmp, "src")
        os.makedirs(src)
        for uid, dbhs, radius in (("plot_a", [0.3, 0.4, 0.5], 10.0),
                                  ("plot_b", [0.2], 20.0)):
            rows = "\n".join(f"{i+1:03d},{x},{y},{d},20.0,HW"
                             for i, (x, y, d) in enumerate(zip(
                                 np.linspace(1, 5, len(dbhs)),
                                 np.linspace(1, 5, len(dbhs)), dbhs)))
            with open(os.path.join(src, f"{uid}.csv"), "w") as f:
                f.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\n" + rows + "\n")
            with open(os.path.join(src, f"{uid}_report.json"), "w") as f:
                json.dump({"parameters": {"plot_shape": "circle",
                                           "plot_radius_m": radius}}, f)
        out = os.path.join(tmp, "out")
        man = vary_env.vary([src], out, seed=7, force=True, verbose=False)

        check("e2e: one env sidecar per plot table, tables + reports copied",
              all(os.path.exists(os.path.join(out, f"{u}{e}"))
                  for u in ("plot_a", "plot_b") for e in (".csv", ".env.json"))
              and all(os.path.exists(os.path.join(out, f"{u}_report.json"))
                      for u in ("plot_a", "plot_b"))
              and os.path.exists(os.path.join(out, "vary_env_manifest.json"))
              and len(man["plots"]) == 2)

        import run_pipeline
        for rec in man["plots"]:
            uid = rec["plot_uid"]
            env = run_pipeline._load_env(os.path.join(out, f"{uid}.csv"))
            check(f"e2e: {uid} sidecar picked up by run_pipeline._load_env",
                  env is not None and "shrub_cover" in env, str(env))
            lo, hi = rec["cover_bounds"]
            check(f"e2e: {uid} T within BA/A bounds, covers sum to T",
                  lo - 1e-9 <= rec["cover_total"] <= hi + 1e-9
                  and abs(env["shrub_cover"] + env["grass_cover"]
                          - rec["cover_total"]) < 1e-9,
                  f"T={rec['cover_total']} bounds={rec['cover_bounds']} "
                  f"shrub={env['shrub_cover']} grass={env['grass_cover']}")
            # BA from the table's DBH, A from the copied report sidecar
            ba_exp = float((np.pi * (np.array([0.3, 0.4, 0.5] if uid == "plot_a"
                                               else [0.2]) / 2) ** 2).sum())
            area_exp = float(np.pi * (10.0 if uid == "plot_a" else 20.0) ** 2)
            check(f"e2e: {uid} manifest BA/A from table DBH + report geometry",
                  abs(rec["basal_area_m2"] - ba_exp) < 1e-6
                  and abs(rec["plot_area_m2"] - area_exp) < 1e-6
                  and abs(rec["ba_frac"] - ba_exp / area_exp) < 1e-6,
                  f"{rec['basal_area_m2']} vs {ba_exp}")
            # the copied table still resolves its geometry via the report
            plot = tree_list.load_plot(os.path.join(out, f"{uid}.csv"))
            check(f"e2e: {uid} copied CSV resolves plot_radius_m from copied report",
                  plot.get("plot_radius_m") == (10.0 if uid == "plot_a" else 20.0))

        # determinism: same seed -> byte-identical sidecars
        out2 = os.path.join(tmp, "out2")
        vary_env.vary([src], out2, seed=7, force=True, verbose=False)
        same = all(open(os.path.join(out, f"plot_{u}.env.json")).read()
                   == open(os.path.join(out2, f"plot_{u}.env.json")).read()
                   for u in ("a", "b"))
        check("e2e: same seed reproduces identical sidecars", same)
        # different seed -> different draws
        out3 = os.path.join(tmp, "out3")
        vary_env.vary([src], out3, seed=8, force=True, verbose=False)
        diff = any(open(os.path.join(out, f"plot_{u}.env.json")).read()
                   != open(os.path.join(out3, f"plot_{u}.env.json")).read()
                   for u in ("a", "b"))
        check("e2e: different seed changes the draws", diff)
        # non-empty out dir without --force refuses
        try:
            vary_env.vary([src], out, seed=7, force=False, verbose=False)
            check("e2e: non-empty out-dir refused without force", False)
        except RuntimeError as e:
            check("e2e: non-empty out-dir refused without force, message names "
                  "--force", "--force" in str(e), str(e))
        # error messages say what failed, not just the bare path
        try:
            replicate.discover_tables([os.path.join(tmp, "no_such_dir")])
            check("err: nonexistent input explained", False)
        except FileNotFoundError as e:
            check("err: nonexistent input says 'does not exist' + cwd",
                  "does not exist" in str(e) and "cwd" in str(e), str(e))
        empty = os.path.join(tmp, "empty_dir")
        os.makedirs(empty)
        try:
            replicate.discover_tables([empty])
            check("err: empty input dir explained", False)
        except RuntimeError as e:
            check("err: empty input dir names the plot_* pattern",
                  "plot_*" in str(e), str(e))
        as_file = os.path.join(tmp, "out_as_file")
        open(as_file, "w").close()
        try:
            vary_env.vary([src], as_file, seed=7, force=True, verbose=False)
            check("err: out-dir path that is a file refused", False)
        except RuntimeError as e:
            check("err: out-dir path that is a file says 'not a directory'",
                  "not a directory" in str(e), str(e))
        blocked = os.path.join(as_file, "out")  # parent path is a file
        try:
            vary_env.vary([src], blocked, seed=7, force=True, verbose=False)
            check("err: uncreatable out-dir explained", False)
        except RuntimeError as e:
            check("err: uncreatable out-dir says 'cannot create output "
                  "directory'", "cannot create output directory" in str(e),
                  str(e))
        # a bad table in the input dir is skipped, not fatal to the batch
        bad = os.path.join(src, "plot_bad.csv")
        open(bad, "w").close()
        check("is_tree_list_csv: empty file is not a canonical table",
              not tree_list.is_tree_list_csv(bad))
        out_bad = os.path.join(tmp, "out_bad")
        man_bad = vary_env.vary([src], out_bad, seed=7, force=True, verbose=False)
        check("batch: empty plot_*.csv recorded in errors, good plots still written",
              len(man_bad["errors"]) == 1
              and "plot_bad" in man_bad["errors"][0]["source"]
              and "canonical" in man_bad["errors"][0]["error"]
              and len(man_bad["plots"]) == 2
              and all(os.path.exists(os.path.join(out_bad, f"plot_{u}.env.json"))
                      for u in ("a", "b")), str(man_bad["errors"]))
        os.remove(bad)
        # CLI: -i/-o interface
        out_cli = os.path.join(tmp, "out_cli")
        vary_env.main(["-i", src, "-o", out_cli, "--seed", "7", "--quiet"])
        check("cli: -i/-o writes manifest + sidecars",
              os.path.exists(os.path.join(out_cli, "vary_env_manifest.json"))
              and os.path.exists(os.path.join(out_cli, "plot_a.env.json"))
              and os.path.exists(os.path.join(out_cli, "plot_b.env.json")))
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


def check_w31_schema(keep: bool = False):
    print("== G. dictionary schema validation (W31) ==")
    import contextlib
    import io
    import shutil
    import tempfile

    import fia_helper
    import param_editor

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    shipped = os.path.join(repo, "data", "functional_groups.json")

    # shipped dictionary: full key set, loads with no warning
    err = io.StringIO()
    with contextlib.redirect_stderr(err):
        db = fia_helper.load_func_group_db(shipped)
    check("shipped dictionary carries the full Section 8.6 key set",
          all(k in db.columns for k in fia_helper.PARAM_SCHEMA_KEYS),
          str([k for k in fia_helper.PARAM_SCHEMA_KEYS if k not in db.columns]))
    check("shipped dictionary loads without a schema-fill warning",
          err.getvalue() == "", err.getvalue()[:120])
    check("shipped bounds are real values (W31 restore)",
          bool(np.isfinite(db.loc["HW", "DBH_MIN"]))
          and bool(np.isfinite(db.loc["HW", "SPLIT_NUM_HI"])))

    # gappy dictionary (the 2026-11-14 failure mode): 6 keys missing
    tmp = tempfile.mkdtemp(prefix="w31_")
    try:
        gappy = {"DEFAULT": {k: v for k, v in json.load(open(shipped))["DEFAULT"].items()
                             if k not in ("DBH_MIN", "DBH_MAX", "HT_MIN", "HT_MAX",
                                          "SPLIT_NUM_LO", "SPLIT_NUM_HI")}}
        gp = os.path.join(tmp, "gappy.json")
        with open(gp, "w") as f:
            json.dump(gappy, f)
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            db2 = fia_helper.load_func_group_db(gp)
        check("gappy dictionary loads with all schema columns present",
              all(k in db2.columns for k in fia_helper.PARAM_SCHEMA_KEYS))
        check("gappy dictionary: bounds/SPLIT_NUM filled with the documented "
              "default (NaN = unlimited / SST default)",
              bool(pd_isna(db2.loc["DEFAULT", "DBH_MIN"]))
              and bool(pd_isna(db2.loc["DEFAULT", "SPLIT_NUM_LO"])))
        check("gappy dictionary load warns on stderr naming the filled keys",
              "W31" in err.getvalue() and "DEFAULT:DBH_MIN" in err.getvalue(),
              err.getvalue()[:120])
        check("filled-None bounds read as unlimited at entry resolution",
              sst_generator.SSTGenerator(param_dict_path=gp).entry_for(
                  "ZZ", dbh=99.0, ht=999.0)["DBH_MAX"] is None)

        # param_editor round-trip: load fills, save writes the full key set
        err = io.StringIO()
        with contextlib.redirect_stderr(err):
            tab = param_editor.load_table(gp)
        check("editor load_table fills the documented defaults too",
              all(k in tab.columns for k in fia_helper.PARAM_SCHEMA_KEYS)
              and "W31" in err.getvalue())
        out = os.path.join(tmp, "roundtrip.json")
        param_editor.save_table(tab, out)
        saved = json.load(open(out))
        check("editor save always writes the full Section 8.6 key set",
              all(set(fia_helper.PARAM_SCHEMA_KEYS) <= set(e)
                  for e in saved.values()),
              str([k for k in fia_helper.PARAM_SCHEMA_KEYS
                   if k not in saved["DEFAULT"]]))

        # a missing no-default key is a hard error, not a silent fill
        bad = {"DEFAULT": {k: v for k, v in gappy["DEFAULT"].items()
                           if k != "A0"}}
        bp = os.path.join(tmp, "bad.json")
        with open(bp, "w") as f:
            json.dump(bad, f)
        try:
            with contextlib.redirect_stderr(io.StringIO()):
                fia_helper.load_func_group_db(bp)
            check("missing no-default key (A0) raises ValueError", False)
        except ValueError as e:
            check("missing no-default key (A0) raises ValueError",
                  "A0" in str(e), str(e)[:100])
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


def pd_isna(v):
    import pandas as pd
    return bool(pd.isna(v))


def check_skeleton_viewer(keep: bool = False):
    print("== H. skeleton viewer headless core (W26) ==")
    import shutil
    import tempfile

    import matplotlib
    matplotlib.use("Agg")
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection

    import skeleton_viewer as sv
    from stem_map import polyline_orders

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    demo = os.path.join(repo, "examples", "plot_demo", "individual_trees",
                        "plot_demo_001", "textual")

    for variant in ("raw", "trimmed"):
        p = os.path.join(demo, f"plot_demo_001_{variant}_skeleton.json")
        sk = sv.load_skeleton(p)
        segs = sv.skeleton_segments(sk)
        n_stem = sum(1 for s in segs if s["kind"] == "stem")
        n_branch = sum(1 for s in segs if s["kind"] == "branch")
        check(f"{variant}: segments == polylines + branches",
              n_stem == len(sk["trunk"]["polylines"])
              and n_branch == len(sk.get("branches", [])),
              f"{n_stem}+{n_branch}")
        orders = [s["order"] for s in segs if s["kind"] == "stem"]
        check(f"{variant}: stem orders match polyline_orders",
              orders == polyline_orders(sk), str(orders))
        ang = [s["angle_deg"] for s in segs if s["angle_deg"] is not None]
        check(f"{variant}: branch angles in (0, 180) deg",
              len(ang) == n_branch
              and all(0.0 < a < 180.0 for a in ang),
              f"{len(ang)} angles")
        # taper radius: base of stem 0 == base_radius_m, non-increasing up
        s0 = next(s for s in segs if s["kind"] == "stem")
        check(f"{variant}: stem taper radius starts at base_radius_m and "
              "decreases",
              abs(s0["radii"][0] - sk["base_radius_m"]) < 1e-9
              and bool(np.all(np.diff(s0["radii"]) <= 1e-9)))

    # synthetic skeleton: vertical trunk + horizontal branch -> 90 deg
    sk = {"trunk": {"polylines": [[[0, 0, 0], [0, 0, 10]]],
                    "segments": [{"branch_order": 0}]},
          "elements": [{"BRANCH_UID": "T00", "BRANCH_ORDER": 0}],
          "height_m": 10.0, "base_radius_m": 0.2,
          "branches": [{"base": [0, 0, 5], "tip": [3, 0, 5], "height_m": 5.0,
                        "radius_m": 0.05, "stem_index": 0, "branch_order": 1,
                        "branch_uid": "B000"}]}
    segs = sv.skeleton_segments(sk)
    check("branch angle vs parent stem: horizontal branch on vertical trunk "
          "== 90 deg",
          segs[1]["angle_deg"] is not None
          and abs(segs[1]["angle_deg"] - 90.0) < 1e-9,
          str(segs[1]["angle_deg"]))

    # figure construction under Agg + render to png/jpeg
    tmp = tempfile.mkdtemp(prefix="w26_")
    try:
        p = os.path.join(demo, "plot_demo_001_trimmed_skeleton.json")
        sk = sv.load_skeleton(p)
        fig_r = sv.build_figure(sk, title="t", show_radius=True,
                                show_ids=True, show_angles=True)
        ax = fig_r.axes[0]
        check("radius mode draws cylinders (Poly3DCollection, non-empty)",
              any(isinstance(c, Poly3DCollection) and len(c.get_facecolor()) > 0
                  for c in ax.collections))
        check("order colorization adds a legend", ax.get_legend() is not None)
        fig_l = sv.build_figure(sk, show_radius=False)
        ax_l = fig_l.axes[0]
        check("polyline mode draws lines, no cylinders",
              any(isinstance(c, Line3DCollection) for c in ax_l.collections)
              and not any(isinstance(c, Poly3DCollection)
                          for c in ax_l.collections))
        png = sv.render_view(fig_r, os.path.join(tmp, "view.png"))
        jpg = sv.render_view(fig_r, os.path.join(tmp, "view.jpg"))
        check("render png written with PNG signature",
              open(png, "rb").read(4) == b"\x89PNG"
              and os.path.getsize(png) > 10000)
        check("render jpg written with JPEG signature",
              open(jpg, "rb").read(2) == b"\xff\xd8"
              and os.path.getsize(jpg) > 10000)
        check("default render path sits next to the skeleton as _view.png",
              sv.default_render_path(p) == p[:-len("_trimmed_skeleton.json")]
              + "_trimmed_skeleton_view.png")
        try:
            sv.render_view(fig_r, os.path.join(tmp, "x.bmp"))
            check("non-png/jpeg render refused", False)
        except ValueError:
            check("non-png/jpeg render refused", True)
        try:
            sv.load_skeleton(os.path.join(repo, "data",
                                          "functional_groups.json"))
            check("non-skeleton JSON refused at load", False)
        except ValueError:
            check("non-skeleton JSON refused at load", True)
        # GUI import-path regression: Figure lives in matplotlib.figure, not
        # the top-level package (run_gui must not ImportError at launch)
        import inspect
        gui_src = inspect.getsource(sv.run_gui)
        check("GUI imports Figure from matplotlib.figure (not top-level)",
              "from matplotlib.figure import Figure" in gui_src
              and "from matplotlib import Figure" not in gui_src)
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


# ---------------------------------------------------------------------------
# I. NO DEGENERATE SUB-CROWN BRANCHES (W34): h2 (max canopy width height) is
#    clamped up to h1 (crown base), and any branch with zero envelope width
#    is skipped, so every recorded branch has positive radius and length
# ---------------------------------------------------------------------------

def check_w34_crown(keep: bool = False):
    print("== I. crown-base clamp + degenerate-branch skip (W34) ==")
    import treesim

    def params(min_can, max_can_w_ht):
        return {
            "height_range": [16.0, 18.0], "diam_range": [0.3, 0.4],
            "split_height_range": [0.2, 0.55], "split_prob": 0.08,
            "num_branches": [70, 110], "min_can_height": min_can,
            "max_can_width": 6.0, "max_can_width_height": max_can_w_ht,
            "tree_top_dist": 2.0, "tree_mid_dist": 0.4,
            "foliage_noise": 0.5, "num_splits": [1, 1],
        }

    # the plot_demo_004 failure mode: ranges overlap so h2 can draw below h1
    np.random.seed(42)
    _pts, sk = treesim.gen_simtree(Np=4000, model_params=params([0.30, 0.55],
                                                                [0.35, 0.65]),
                                   return_skeleton=True)
    h1, h2 = sk["min_canopy_height_m"], sk["max_canopy_width_height_m"]
    check("widest-crown height clamped up to crown base (h2 >= h1)",
          h2 >= h1 - 1e-12, f"h1={h1:.3f} h2={h2:.3f}")
    br = sk["branches"]
    check("every recorded branch has positive radius and length",
          len(br) > 0 and all(b["radius_m"] > 0 and b["length_m"] > 0
                              for b in br),
          f"n={len(br)} min_r={min((b['radius_m'] for b in br), default=0):.5f}")
    check("no branch rooted below the crown base",
          all(b["height_m"] >= h1 - 1e-9 for b in br))

    # forced worst case: h1 fixed at 0.5H, h2 fixed at 0.3H (pre-clamp h2<h1)
    for seed in range(5):
        np.random.seed(seed)
        _pts, sk = treesim.gen_simtree(Np=4000, model_params=params([0.5, 0.5],
                                                                    [0.3, 0.3]),
                                       return_skeleton=True)
        h1, h2 = sk["min_canopy_height_m"], sk["max_canopy_width_height_m"]
        ok = h2 >= h1 - 1e-12 and all(b["radius_m"] > 0 and b["length_m"] > 0
                                      for b in sk["branches"])
        check(f"forced h2<h1 ranges (seed {seed}): h2==h1, no degenerate "
              f"branches", ok,
              f"h1={h1:.3f} h2={h2:.3f} n={len(sk['branches'])}")

    # committed demo: no zero-radius branches in any tree skeleton
    for p in sorted(glob.glob(os.path.join(
            DEMO_PLOT, "individual_trees", "*", "textual",
            "*_trimmed_skeleton.json"))):
        sk = json.load(open(p))
        r0 = [b for b in sk["branches"] if b["radius_m"] <= 0]
        check(f"demo {os.path.basename(p)}: no zero-radius branches",
              not r0, f"{len(r0)} degenerate")


# ---------------------------------------------------------------------------
# J. PARAM EDITOR DERIVES A DICTIONARY FROM A TREE LIST (W20): the open path
#    sniffs content; a tree list derives per-code entries (bounds from
#    observed DBH/HT, shape keys inherited from the resolved group)
# ---------------------------------------------------------------------------

def check_w20_derive(keep: bool = False):
    print("== J. param editor derives a dictionary from a tree list (W20) ==")
    import shutil
    import tempfile

    import pandas as pd

    import fia_helper
    import param_editor

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tmp = tempfile.mkdtemp(prefix="w20_")
    try:
        csv = os.path.join(tmp, "plot_tl.csv")
        with open(csv, "w") as fh:
            fh.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\n"
                     "t1,0,0,0.30,20,HW\n"
                     "t2,1,1,0.50,28,HW\n"
                     "t3,2,2,0.20,15,108\n"      # SPCD 108 -> PP -> not in base -> DEFAULT
                     "t4,3,3,0.40,30,ZZ\n")      # unknown -> DEFAULT
        jsn = os.path.join(tmp, "plot_tl.json")
        json.dump({"plot_uid": "tl",
                   "trees": [{"TREE_UID": "a", "X": 0, "Y": 0, "DBH": 0.25,
                              "HT": 18, "TREE_CODE": "SW"}]},
                  open(jsn, "w"))

        fg = os.path.join(repo, "data", "functional_groups.json")
        legacy = os.path.join(repo, "examples", "plot_demo.csv")

        check("sniff: tree-list CSV detected", param_editor.is_tree_list_source(csv))
        check("sniff: tree-list JSON detected", param_editor.is_tree_list_source(jsn))
        check("sniff: dictionary JSON not a tree list",
              not param_editor.is_tree_list_source(fg))
        check("sniff: legacy SST param CSV not a tree list",
              not param_editor.is_tree_list_source(legacy))

        base = fia_helper.load_func_group_db(fg)
        df = param_editor.derive_dictionary(csv)
        codes = set(df["FUNC_GROUP"])
        check("derived table keeps the base entries (DEFAULT present)",
              {"DEFAULT", "SW", "HW"} <= codes)
        check("derived table adds one entry per distinct TREE_CODE",
              {"HW", "108", "ZZ"} <= codes)
        check("derived table carries the full Section 8.6 key set",
              set(fia_helper.PARAM_SCHEMA_KEYS) <= set(df.columns))
        hw = df.set_index("FUNC_GROUP").loc["HW"]
        check("HW bounds = observed min/max DBH/HT of its trees",
              hw["DBH_MIN"] == 0.30 and hw["DBH_MAX"] == 0.50
              and hw["HT_MIN"] == 20.0 and hw["HT_MAX"] == 28.0,
              str([hw["DBH_MIN"], hw["DBH_MAX"], hw["HT_MIN"], hw["HT_MAX"]]))
        check("HW shape keys inherited from base HW entry",
              hw["A0"] == base.loc["HW", "A0"]
              and hw["SPLIT_PROB"] == base.loc["HW", "SPLIT_PROB"])
        d108 = df.set_index("FUNC_GROUP").loc["108"]
        check("SPCD 108 resolves through the map to DEFAULT's shape keys",
              d108["A0"] == base.loc["DEFAULT", "A0"]
              and d108["DBH_MIN"] == 0.20 and d108["HT_MAX"] == 15.0)
        check("derived DESCRIPTION records provenance",
              "plot_tl.csv" in str(hw["DESCRIPTION"])
              and "2 tree(s)" in str(hw["DESCRIPTION"]))

        dfj = param_editor.derive_dictionary(jsn)
        sw = dfj.set_index("FUNC_GROUP").loc["SW"]
        check("JSON tree list derives too (bounds + inheritance)",
              sw["DBH_MIN"] == 0.25 and sw["HT_MAX"] == 18.0
              and sw["A0"] == base.loc["SW", "A0"])

        via_load = param_editor.load_source(csv)
        check("load_source derives from a tree list",
              set(via_load["FUNC_GROUP"]) >= {"HW", "108", "ZZ"})
        dic = param_editor.load_source(fg)
        ref = param_editor.load_table(fg)
        check("load_source leaves dictionary files on the old path",
              list(dic.columns) == list(ref.columns)
              and set(dic["FUNC_GROUP"]) == set(ref["FUNC_GROUP"]))

        # adversarial sniff cases (review 2026-11-27): a dictionary may carry
        # a FUNC_GROUP literally named "trees"; empty trees array is not a list
        trap = os.path.join(tmp, "trap.json")
        obj = json.load(open(fg))
        obj["trees"] = dict(obj["DEFAULT"])       # group named "trees"
        json.dump(obj, open(trap, "w"))
        check("dictionary JSON with a 'trees' group is not sniffed as a list",
              not param_editor.is_tree_list_source(trap)
              and "trees" in param_editor.load_source(trap)["FUNC_GROUP"].values)
        empty = os.path.join(tmp, "empty.json")
        json.dump({"trees": []}, open(empty, "w"))
        check("empty trees array is not a tree-list source",
              not param_editor.is_tree_list_source(empty))

        # save -> reopen round-trip of a derived dictionary whose entry is
        # named "trees": the saved file must reopen through load_source
        tr = os.path.join(tmp, "plot_tr.csv")
        with open(tr, "w") as fh:
            fh.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\nt1,0,0,0.3,20,trees\n")
        derived = param_editor.derive_dictionary(tr)
        out = os.path.join(tmp, "derived.json")
        param_editor.save_table(derived, out)
        back = param_editor.load_source(out)
        check("derived dictionary with a 'trees' entry saves and reopens",
              "trees" in set(back["FUNC_GROUP"])
              and not param_editor.is_tree_list_source(out))

        # TREE_CODE robustness: inf must not crash resolution; all-numeric
        # code column must derive an entry named '108', not '108.0'
        inf = os.path.join(tmp, "plot_inf.csv")
        with open(inf, "w") as fh:
            fh.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\nt1,0,0,0.3,20,inf\n")
        try:
            dfinf = param_editor.derive_dictionary(inf)
            check("TREE_CODE 'inf' resolves to DEFAULT without OverflowError",
                  "inf" in set(dfinf["FUNC_GROUP"])
                  and dfinf.set_index("FUNC_GROUP").loc["inf", "A0"]
                  == base.loc["DEFAULT", "A0"])
        except OverflowError:
            check("TREE_CODE 'inf' resolves to DEFAULT without OverflowError",
                  False, "OverflowError escaped")

        # same guard on the generation path (sst_generator, not just the
        # editor): non-finite numeric codes must resolve to DEFAULT, and
        # entry_for must not raise (generate_trees calls it per tree)
        gen = sst_generator.SSTGenerator(param_dict_path=fg)
        for bad_code in ("inf", "-inf", "1e999", "nan"):
            try:
                resolved = gen.resolve_tree_code(bad_code)
                entry = gen.entry_for(bad_code, 0.3, 20.0)
                check(f"generator resolve_tree_code({bad_code!r}) -> DEFAULT "
                      "without OverflowError",
                      resolved == "DEFAULT"
                      and entry["A0"] == base.loc["DEFAULT", "A0"])
            except OverflowError:
                check(f"generator resolve_tree_code({bad_code!r}) -> DEFAULT "
                      "without OverflowError", False, "OverflowError escaped")
        check("generator _spcd_mapped('inf') returns None",
              gen._spcd_mapped("inf") is None)

        # 2026-12-14 review: the treesim global-RNG bridge is scoped —
        # build() must leave numpy's global RNG state untouched
        st0 = np.random.get_state()
        gen.build(np.random.default_rng(7), 0.4, 25.0, "HW",
                  dict(gen.entry_for("HW", 0.4, 25.0)))
        st1 = np.random.get_state()
        check("tree build restores numpy global RNG state (no leak)",
              st0[0] == st1[0] and bool((st0[1] == st1[1]).all())
              and st0[2:] == st1[2:])

        # 2026-12-14 review: validation + CLI guards (no raw tracebacks,
        # no assert-based checks, no unseeded RNG fallbacks)
        import assemble_plot
        import vegetation
        import subprocess
        for bad_step in (0, 25):
            try:
                assemble_plot.assemble_plot(legacy, rotation_step=bad_step)
                check(f"rotation_step={bad_step} rejected with ValueError",
                      False)
            except ValueError:
                check(f"rotation_step={bad_step} rejected with ValueError "
                      "(not assert/ZeroDivisionError)", True)
            except ZeroDivisionError:
                check(f"rotation_step={bad_step} rejected with ValueError",
                      False, "ZeroDivisionError escaped")
        try:
            assemble_plot.resolve_collisions([], rng=None)
            check("resolve_collisions without rng raises ValueError", False)
        except ValueError:
            check("resolve_collisions without rng raises ValueError", True)
        try:
            vegetation.gen_shrub_ellipsoid_mesh(1.0, 1.0, rng=None)
            check("shrub mesh without rng raises ValueError", False)
        except ValueError:
            check("shrub mesh without rng raises ValueError", True)

        r = subprocess.run([sys.executable,
                            os.path.join(repo, "run_pipeline.py"),
                            "/nonexistent_dir_xyz"], capture_output=True,
                           text=True)
        check("run_pipeline on missing dir: clean error, no traceback",
              r.returncode == 1 and "Traceback" not in r.stderr
              and "run_pipeline.py:" in r.stderr, r.stderr[-160:])
        r = subprocess.run([sys.executable,
                            os.path.join(repo, "generate_trees.py"),
                            "/nonexistent.json"], capture_output=True, text=True)
        check("generate_trees on missing file: clean error, no traceback",
              r.returncode == 1 and "Traceback" not in r.stderr,
              r.stderr[-160:])
        r = subprocess.run([sys.executable,
                            os.path.join(repo, "colorize_plot.py"), "--help"],
                           capture_output=True, text=True)
        check("colorize_plot --help prints usage, no traceback",
              "usage:" in (r.stderr + r.stdout)
              and "Traceback" not in r.stderr)

        # run_pipeline refuses a plotdir another run holds (W35 race guard)
        import fcntl
        lockdir = os.path.join(tmp, "locked")
        os.makedirs(lockdir)
        lf = open(os.path.join(lockdir, ".pipeline.lock"), "w")
        fcntl.flock(lf, fcntl.LOCK_EX)
        try:
            r = subprocess.run([sys.executable,
                                os.path.join(repo, "run_pipeline.py"), lockdir],
                               capture_output=True, text=True)
            check("run_pipeline on a locked plotdir exits 1 with a clear "
                  "message",
                  r.returncode == 1 and "another run holds" in r.stderr
                  and "Traceback" not in r.stderr, r.stderr[-160:])
        finally:
            lf.close()

        # gap probes: editor preview path (seeded_stream), build
        # determinism, fia_helper seedless reproducibility, one more CLI
        # guard, gitignore pin
        tab0 = param_editor.load_table(fg).iloc[0]
        st0 = np.random.get_state()
        s1 = param_editor.generate_samples(tab0, 1, seed=3, points=1200)
        st1 = np.random.get_state()
        s2 = param_editor.generate_samples(tab0, 1, seed=3, points=1200)
        check("editor preview: deterministic per seed, global RNG untouched",
              len(s1) == 1 and np.array_equal(np.asarray(s1[0][0]),
                                             np.asarray(s2[0][0]))
              and st0[0] == st1[0] and bool((st0[1] == st1[1]).all())
              and st0[2:] == st1[2:])
        m1 = gen.build(np.random.default_rng(11), 0.4, 25.0, "HW",
                       dict(gen.entry_for("HW", 0.4, 25.0)))
        m2 = gen.build(np.random.default_rng(11), 0.4, 25.0, "HW",
                       dict(gen.entry_for("HW", 0.4, 25.0)))
        check("tree build with the same seed is deterministic",
              np.array_equal(m1.points, m2.points)
              and json.dumps(m1.skeleton, sort_keys=True, default=str)
              == json.dumps(m2.skeleton, sort_keys=True, default=str))
        r = subprocess.run([sys.executable, os.path.join(repo, "assemble_plot.py"),
                            "/nonexistent.csv"], capture_output=True, text=True)
        check("assemble_plot on missing csv: clean error, no traceback",
              r.returncode == 1 and "Traceback" not in r.stderr
              and "assemble_plot.py:" in r.stderr, r.stderr[-160:])
        import shutil
        fa, fb = os.path.join(tmp, "fia_a"), os.path.join(tmp, "fia_b")
        ok = True
        for d in (fa, fb):
            r = subprocess.run([sys.executable, os.path.join(repo, "fia_helper.py"),
                                os.path.join(repo, "CA_TREE_SMALL.csv"),
                                "-o", d, "-r", "15"],
                               capture_output=True, text=True)
            ok = ok and r.returncode == 0
        ca = sorted(glob.glob(os.path.join(fa, "plot_*.csv")))
        cb = sorted(glob.glob(os.path.join(fb, "plot_*.csv")))
        check("fia_helper without --seed is reproducible (default 42)",
              ok and len(ca) == len(cb) and len(ca) > 0
              and all(open(a, "rb").read() == open(b, "rb").read()
                      for a, b in zip(ca, cb)))
        r = subprocess.run(["git", "check-ignore", "example001.las"],
                           cwd=repo, capture_output=True, text=True)
        check("example001.las is gitignored", r.returncode == 0)
        num = os.path.join(tmp, "plot_num.csv")
        with open(num, "w") as fh:
            fh.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\n"
                     "a,0,0,0.3,20,108\nb,1,1,0.4,25,108\n")
        dfn = param_editor.derive_dictionary(num)
        check("all-numeric TREE_CODE column derives entry '108' (not '108.0')",
              "108" in set(dfn["FUNC_GROUP"])
              and "108.0" not in set(dfn["FUNC_GROUP"]))

        # non-finite sizes are rejected at tree-list validation (Section 8.1)
        bad = os.path.join(tmp, "plot_bad.csv")
        with open(bad, "w") as fh:
            fh.write("TREE_UID,X,Y,DBH,HT,TREE_CODE\nt1,0,0,inf,20,HW\n")
        try:
            param_editor.derive_dictionary(bad)
            check("non-finite DBH rejected by tree-list validation", False)
        except ValueError:
            check("non-finite DBH rejected by tree-list validation", True)

        # 2026-12-14 review: X/Y/Z are validated too — a non-finite position
        # must not pass validation and poison placement downstream
        import tree_list
        for col, val in (("X", "inf"), ("Y", "nan"), ("Z", "-inf")):
            row = {"TREE_UID": "t1", "X": 0.0, "Y": 0.0, "Z": 1.5,
                   "DBH": 0.3, "HT": 20.0, "TREE_CODE": "HW"}
            row[col] = val
            try:
                tree_list.validate_plot({"trees": [row]})
                check(f"non-finite {col} rejected by validate_plot", False)
            except ValueError:
                check(f"non-finite {col} rejected by validate_plot", True)
        try:
            tree_list.validate_plot({"trees": [
                {"TREE_UID": "t1", "X": 0, "Y": 0, "DBH": "abc", "HT": 20.0,
                 "TREE_CODE": "HW"}]})
            check("non-numeric DBH rejected with a friendly ValueError", False)
        except ValueError as e:
            check("non-numeric DBH rejected with a friendly ValueError",
                  "non-numeric" in str(e))

        # editor readback: the label column stays a string (a numeric-looking
        # group code must not become 312.0 and crash/rename on Generate)
        check("coerce_cell keeps column 0 a string",
              param_editor.coerce_cell(0, "312") == "312"
              and isinstance(param_editor.coerce_cell(0, "312"), str))
        check("coerce_cell numerifies other columns when parseable",
              param_editor.coerce_cell(2, "0.5") == 0.5
              and param_editor.coerce_cell(2, "abc") == "abc")

        # duplicate group labels are a clear error, not an ambiguous-Series crash
        dup = df.copy()
        dup = pd.concat([dup, dup.iloc[[0]]], ignore_index=True)
        try:
            fia_helper.ensure_param_schema(dup, source="dup")
            check("duplicate FUNC_GROUP rejected with a clear ValueError", False)
        except ValueError as e:
            check("duplicate FUNC_GROUP rejected with a clear ValueError",
                  "duplicate FUNC_GROUP" in str(e))
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


# ---------------------------------------------------------------------------
# K. PARQUET DATASET MODE + PLOT-LEVEL MULTIPROCESSING (W35): per-object
#    sidecars become per-plot dataset/*.parquet partitions; plot-level files
#    stay JSON; serial == parallel; done-marker resume
# ---------------------------------------------------------------------------

def check_w35_dataset(keep: bool = False):
    print("== K. parquet dataset mode + workers (W35) ==")
    import shutil
    import subprocess
    import tempfile

    import dataset_store
    import layout

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tmp = tempfile.mkdtemp(prefix="w35_")
    try:
        # --- unit: upsert merges column groups instead of clobbering ------
        p = os.path.join(tmp, "plot_u")
        os.makedirs(p)
        dataset_store.record_tree_generation(
            p, {"tree_uid": "001", "plot_uid": "plot_u", "tree_id": 1,
                "func_group": "HW", "x": 1.0, "y": 2.0}, {"tree_uid": "001"})
        dataset_store.record_tree_info(p, "001", {"TREE_DBH": 0.4})
        row = dataset_store.tree_row(p, "001")
        check("upsert merges: generation survives the info write",
              json.loads(row["generation_json"])["func_group"] == "HW"
              and json.loads(row["info_json"])["TREE_DBH"] == 0.4
              and int(row["tree_id"]) == 1)

        # --- unit: skeleton round-trips through the partition -------------
        demo_skel = os.path.join(repo, "examples", "plot_demo",
                                 "individual_trees", "plot_demo_004",
                                 "textual", "plot_demo_004_trimmed_skeleton.json")
        sk = json.load(open(demo_skel))
        p2 = os.path.join(tmp, "plot_s")
        os.makedirs(p2)
        dataset_store.record_tree_generation(
            p2, {"tree_uid": sk["tree_uid"], "plot_uid": "plot_s",
                 "tree_id": sk["tree_id"], "func_group": "HW", "x": 0, "y": 0},
            sk)
        dataset_store.record_trimmed_skeleton(p2, sk)
        back = dataset_store.skeleton_from_elements(p2, sk["tree_uid"], "trimmed")
        check("elements round-trip: same uids/orders/radii",
              [(e["BRANCH_UID"], e["BRANCH_ORDER"], round(e["BRANCH_RADIUS"], 9))
               for e in back["elements"]]
              == [(e["BRANCH_UID"], e["BRANCH_ORDER"], round(e["BRANCH_RADIUS"], 9))
                  for e in sk["elements"]])
        check("branch geometry round-trips (base/tip)",
              len(back["branches"]) == len(sk["branches"])
              and all(abs(b1["base"][0] - b2["base"][0]) < 1e-9
                      for b1, b2 in zip(sorted(back["branches"],
                                                   key=lambda b: b["base"]),
                                        sorted(sk["branches"],
                                               key=lambda b: b["base"]))))
        check("trunk polylines + segments rebuilt",
              len(back["trunk"]["polylines"]) == len(sk["trunk"]["polylines"])
              and len(back["trunk"]["segments"]) == len(sk["trunk"]["segments"]))

        # export re-materializes the JSON sidecars
        out = os.path.join(tmp, "export")
        written = dataset_store.export_plot_json(p2, out)
        check("export_plot_json writes skeleton + generation JSON",
              any(w.endswith("_trimmed_skeleton.json") for w in written)
              and any(w.endswith("_generation.json") for w in written))

        # --- e2e: mini pipeline run in parquet mode vs json mode -----------
        src_csv = os.path.join(repo, "examples", "plot_demo.csv")
        runs = {}
        for mode in ("parquet", "json"):
            d = os.path.join(tmp, f"run_{mode}")
            os.makedirs(d)
            shutil.copy(src_csv, d)
            r = subprocess.run(
                [sys.executable, os.path.join(repo, "run_pipeline.py"), d,
                 "--radius", "15", "--seed", "42", "--points-per-metre", "64",
                 "--generate-dtm", "--canopy-map", "--understory",
                 "--extract-trees", "--store", mode],
                capture_output=True, text=True)
            check(f"mini pipeline run ({mode} mode) exits 0",
                  r.returncode == 0, (r.stderr or "")[-300:])
            runs[mode] = os.path.join(d, "plot_demo")

        pp, jp = runs["parquet"], runs["json"]
        check("parquet mode: dataset partitions exist",
              all(os.path.isfile(dataset_store.table_path(pp, t))
                  for t in (dataset_store.TREES_TABLE,
                            dataset_store.ELEMENTS_TABLE)))
        check("parquet mode: scene JSON records store=parquet",
              json.load(open(os.path.join(
                  pp, "plot_placement", "textual",
                  "plot_demo_scene.json")))["store"] == "parquet")
        check("parquet mode: no per-tree skeleton JSONs",
              not glob.glob(os.path.join(
                  pp, "individual_trees", "*", "textual",
                  "*_skeleton.json")))
        check("parquet mode: plot-level info/scene JSON stay",
              os.path.isfile(os.path.join(pp, "plot_placement", "textual",
                                          "plot_demo_info.json")))
        check("json mode: per-tree skeleton JSONs exist (debug mode)",
              bool(glob.glob(os.path.join(
                  jp, "individual_trees", "*", "textual",
                  "*_trimmed_skeleton.json"))))
        check("resume marker written",
              dataset_store.is_done(pp) and dataset_store.is_done(jp))

        # mode equivalence: clouds identical, elements identical
        import laspy
        import numpy as np
        ca = laspy.read(glob.glob(os.path.join(
            pp, "plot_placement", "las", "*.laz"))[0])
        cb = laspy.read(glob.glob(os.path.join(
            jp, "plot_placement", "las", "*.laz"))[0])
        xa = np.sort(np.vstack([np.asarray(ca.x), np.asarray(ca.y),
                                np.asarray(ca.z)]).T, axis=0)
        xb = np.sort(np.vstack([np.asarray(cb.x), np.asarray(cb.y),
                                np.asarray(cb.z)]).T, axis=0)
        check("parquet vs json: retained cloud identical",
              len(ca.x) == len(cb.x) and float(np.abs(xa - xb).max()) == 0.0)
        ep = dataset_store.read_elements(pp)
        ej = []
        for f in sorted(glob.glob(os.path.join(
                jp, "individual_trees", "*", "textual",
                "*_trimmed_skeleton.json"))):
            ej += json.load(open(f))["elements"]
        check("parquet vs json: trimmed element count matches",
              len(ep[ep["stage"] == "trimmed"]) == len(ej),
              f"{len(ep[ep['stage'] == 'trimmed'])} vs {len(ej)}")

        # 2026-12-14 review follow-up: in parquet mode the flat sidecar
        # JSONs do not exist, so restructure/terrain must take tree uids from
        # the dataset partition, not from filenames/scene/listdir
        n_map = len(dataset_store.tree_id_map(pp))
        scene_p = json.load(open(os.path.join(
            pp, "plot_placement", "textual", "plot_demo_scene.json")))
        scene_j = json.load(open(os.path.join(
            jp, "plot_placement", "textual", "plot_demo_scene.json")))
        check("parquet mode: restructure records every tree in scene['trees']",
              n_map > 0 and len(scene_p["trees"]) == n_map,
              f"{len(scene_p.get('trees', {}))} vs {n_map}")
        check("parquet vs json: scene['trees'] count matches",
              len(scene_p["trees"]) == len(scene_j["trees"]))
        check("parquet mode: staged per-tree clouds cleaned from the flat dir",
              not glob.glob(os.path.join(pp, "individual_trees", "*_raw.laz"))
              and not glob.glob(os.path.join(
                  pp, "individual_trees", "*_trimmed.laz")))
        n_dtm_p = len(glob.glob(os.path.join(
            pp, "individual_trees", "*", "textual", "*_dtm.asc")))
        n_dtm_j = len(glob.glob(os.path.join(
            jp, "individual_trees", "*", "textual", "*_dtm.asc")))
        check("parquet mode: tree DTM crops written for every tree",
              n_dtm_p == n_map, f"{n_dtm_p} vs {n_map}")
        check("parquet vs json: tree DTM crop count matches",
              n_dtm_p == n_dtm_j, f"{n_dtm_p} vs {n_dtm_j}")

        # 2026-12-14 review follow-up: extraction records each per-object
        # cloud's relative path in the parquet rows too (spec Section 8.2),
        # not only in the scene JSON
        ep2 = dataset_store.read_trees(pp)
        check("parquet mode: tree_las_rel populated, files exist",
              ep2["tree_las_rel"].notna().all()
              and all(os.path.isfile(os.path.join(os.path.dirname(pp), str(r)))
                      for r in ep2["tree_las_rel"]))
        es2 = dataset_store.read_shrubs(pp)
        check("parquet mode: shrub_las_rel populated, files exist",
              len(es2) > 0 and es2["shrub_las_rel"].notna().all()
              and all(os.path.isfile(os.path.join(os.path.dirname(pp), str(r)))
                      for r in es2["shrub_las_rel"]))
        stage_p, _ = layout.resolve_cloud_stage(pp, "plot_demo")
        stage_j, _ = layout.resolve_cloud_stage(jp, "plot_demo")
        json_links = {str(u): v.get(f"{stage_j}_las")
                      for u, v in scene_j["trees"].items()}
        check("parquet vs json: tree_las_rel matches the json scene links",
              stage_p == stage_j
              and {str(u): str(r) for u, r in zip(ep2["tree_uid"],
                                                 ep2["tree_las_rel"])}
              == {u: l for u, l in json_links.items() if l})

        # 2026-12-14 review: atomic writes — tables/marker/scene land via
        # temp + os.replace (no .tmp left behind), and a corrupt scene JSON
        # raises in build_info._scene instead of reading back as {}
        aj = os.path.join(tmp, "atomic.json")
        layout.write_json_atomic(aj, {"a": 1})
        check("write_json_atomic: parseable output, no temp file left",
              json.load(open(aj)) == {"a": 1}
              and not glob.glob(os.path.join(tmp, "*.tmp")))
        check("parquet tables + done marker leave no temp files",
              not glob.glob(os.path.join(pp, "dataset", "*.tmp"))
              and not glob.glob(os.path.join(pp, ".pipeline_done.tmp"))
              and len(dataset_store.read_trees(pp)) == n_map)
        import build_info
        scene_p_path = os.path.join(pp, "plot_placement", "textual",
                                    "plot_demo_scene.json")
        orig_scene = open(scene_p_path).read()
        with open(scene_p_path, "w") as fh:
            fh.write("{truncated")
        try:
            build_info._scene(pp, "plot_demo")
            check("corrupt scene JSON raises in build_info._scene", False)
        except json.JSONDecodeError:
            check("corrupt scene JSON raises in build_info._scene", True)
        finally:
            layout.write_json_atomic(scene_p_path, json.loads(orig_scene))

        # resume: a second run skips the done plot
        r = subprocess.run(
            [sys.executable, os.path.join(repo, "run_pipeline.py"),
             os.path.dirname(pp), "--radius", "15", "--seed", "42",
             "--points-per-metre", "64", "--store", "parquet"],
            capture_output=True, text=True)
        check("resume: done plot skipped on re-run",
              r.returncode == 0 and "skipped" in r.stdout)

        # viewer shim: find_skeletons/load_skeleton on the parquet plot dir
        import skeleton_viewer as sv
        paths = sv.find_skeletons(pp)
        check("viewer shim: pseudo-paths per tree",
              len(paths) == len(dataset_store.tree_id_map(pp))
              and all(p.startswith(sv.PARQUET_PREFIX) for p in paths))
        sk2 = sv.load_skeleton(paths[0])
        check("viewer shim: skeleton loads from partition",
              bool(sk2.get("trunk", {}).get("polylines"))
              and bool(sk2.get("elements")))
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


# ---------------------------------------------------------------------------
# L. HELIOS++ SCAN STAGE (W8): voxelized-cloud path — survey/scene XML shape,
#    xyz export, export-only mode without a binary, real mini simulation with
#    the helios env (guarded), determinism at -j 1, run_pipeline --helios
# ---------------------------------------------------------------------------

def check_helios(keep: bool = False):
    print("== L. HELIOS++ scan stage (W8) ==")
    import shutil
    import subprocess
    import tempfile
    import xml.etree.ElementTree as ET

    import las
    import layout
    import helios_scan

    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    tmp = tempfile.mkdtemp(prefix="w8_helios_")
    try:
        # synthetic mini plot: one canonical understory cloud + scene JSON
        plot_dir = os.path.join(tmp, "plot_mini")
        uid = "plot_mini"
        rng = np.random.default_rng(7)
        n = 2000
        xyz = np.column_stack([
            rng.uniform(-5, 5, n), rng.uniform(-5, 5, n),
            np.abs(rng.normal(2, 2, n)).clip(0, 8)])
        las.export_canonical_las(
            layout.plot_path(plot_dir, uid, "understory_las"), xyz,
            {"classification": np.where(xyz[:, 2] < 0.1, 0, 3).astype(np.uint8),
             "tree_id": np.zeros(n, dtype=np.int32),
             "branch_code": np.ones(n, dtype=np.uint8)})
        scene_path = layout.plot_path(plot_dir, uid, "scene")
        layout.write_json_atomic(scene_path, {
            "plot_uid": uid, "store": "json",
            "plot_files": {"understory_las":
                           layout.plot_rel(plot_dir, uid, "understory_las")}})

        # --- export-only mode (no binary needed) --------------------------
        block = helios_scan.run_helios_scan(plot_dir, uid, source="understory",
                                            export_only=True, seed=42,
                                            verbose=False)
        check("export-only: simulated flag false, command recorded",
              block["simulated"] is False and block["point_count"] == 0
              and block["command"] and block["n_input_points"] == n)
        check("export-only: survey/scene/xyz files written",
              all(os.path.isfile(layout.plot_path(plot_dir, uid, k))
                  for k in ("helios_survey", "helios_scene", "helios_xyz",
                            "helios_log")))
        scene = json.load(open(scene_path))
        check("export-only: scene helios block (source stage, seed, links)",
              scene["helios"]["simulated"] is False
              and scene["helios"]["source_stage"] == "understory"
              and scene["helios"]["seed"] == 42
              and scene["helios"]["source_cloud"].endswith("_understory.laz"))

        # --- XML shape (v2.2.2, verified against the shipped XSDs) --------
        sv = ET.parse(layout.plot_path(plot_dir, uid, "helios_survey")).getroot()
        s = sv.find("survey")
        leg = s.find("leg")
        ps = leg.find("platformSettings")
        ss = leg.find("scannerSettings")
        check("survey XML: asset-id refs, seed, static leg, scannerSettings",
              s.get("scanner") == "scanners_tls.xml#panoscanner"
              and s.get("platform") == "platforms.xml#tripod"
              and s.get("seed") == "42"
              and s.get("scene", "").endswith("#plot")
              and ps.get("movePerSec_m") == "0"
              and float(ps.get("z")) == 1.7
              and ss.get("headRotateStop_deg") == "360.0"
              and ss.get("beamDivergence_rad") == "0.0003")
        sc = ET.parse(layout.plot_path(plot_dir, uid, "helios_scene")).getroot()
        f = sc.find("scene/part/filter")
        params = {p.get("key"): p.get("value") for p in f.findall("param")}
        check("scene XML: xyzloader + voxelSize + matname",
              f.get("type") == "xyzloader" and params["voxelSize"] == "0.1"
              and params["matname"] == "conifer"
              and params["filepath"].endswith(".xyz"))
        rows = open(layout.plot_path(plot_dir, uid, "helios_xyz")
                    ).read().splitlines()
        check("xyz export: one row per input point",
              len(rows) == n and len(rows[0].split()) == 3)

        # --- run_pipeline wiring: --helios appends the stage (dry run) ----
        d = os.path.join(tmp, "pipe")
        os.makedirs(d)
        shutil.copy(os.path.join(repo, "examples", "plot_demo.csv"), d)
        r = subprocess.run(
            [sys.executable, os.path.join(repo, "run_pipeline.py"), d,
             "--radius", "15", "--seed", "42", "--helios",
             "--helios-export-only", "--dry-run"],
            capture_output=True, text=True)
        check("run_pipeline --helios: helios_scan.py stage in the chain",
              r.returncode == 0 and "helios_scan.py" in r.stdout
              and "--export-only" in r.stdout and "--seed 42" in r.stdout,
              (r.stderr or "")[-200:])
        r2 = subprocess.run(
            [sys.executable, os.path.join(repo, "run_pipeline.py"), d,
             "--radius", "15", "--seed", "42", "--dry-run"],
            capture_output=True, text=True)
        check("run_pipeline without --helios: no helios stage",
              "helios_scan.py" not in r2.stdout)

        # --- real mini simulation when a HELIOS binary is available -------
        bin_path, cmd = helios_scan.find_helios_bin()
        if cmd is None:
            print("  (no helios binary on this box; skipping the live sim)")
            check("live sim skipped cleanly (no binary)", True)
        else:
            kw = dict(source="understory", seed=42, voxel_size=0.2,
                      scan_angle_deg=120.0, vertical_min_deg=120.0,
                      vertical_max_deg=240.0,
                      horizontal_resolution_deg=0.5,
                      vertical_resolution_deg=0.5, verbose=False)
            b1 = helios_scan.run_helios_scan(plot_dir, uid, **kw)
            out = layout.plot_path(plot_dir, uid, "helios_las", create=False)
            import laspy
            acq = laspy.read(out)
            scene = json.load(open(scene_path))
            check("live sim: acquisition cloud written, scene block complete",
                  b1["simulated"] is True and os.path.isfile(out)
                  and len(acq.points) > 0
                  and scene["helios"]["point_count"] == len(acq.points)
                  and scene["helios"]["output_cloud"].endswith("_helios.laz")
                  and scene["helios"].get("helios_version"))
            b2 = helios_scan.run_helios_scan(plot_dir, uid, **kw)
            acq2 = laspy.read(out)
            check("live sim: same seed + -j 1 is bit-deterministic",
                  len(acq2.points) == len(acq.points)
                  and np.array_equal(np.asarray(acq.x), np.asarray(acq2.x))
                  and np.array_equal(np.asarray(acq.y), np.asarray(acq2.y))
                  and np.array_equal(np.asarray(acq.z), np.asarray(acq2.z)))
    finally:
        if not keep:
            shutil.rmtree(tmp, ignore_errors=True)


def main(keep: bool = False) -> int:
    print("review-round regression suite (W22-W35 probes)")
    check_shrub_placement(keep)
    check_split_rule(keep)
    check_demo_contract(keep)
    check_stem_mask_rules(keep)
    check_chm_mask_rules(keep)
    check_vary_env(keep)
    check_w31_schema(keep)
    check_skeleton_viewer(keep)
    check_w34_crown(keep)
    check_w20_derive(keep)
    check_w35_dataset(keep)
    check_helios(keep)
    print()
    if fails:
        print(f"REVIEW-ROUND SUITE FAILED ({len(fails)}): {fails}")
        return 1
    print("review-round regression suite: all checks passed")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="review-round regression suite")
    ap.add_argument("--keep", action="store_true", default=False)
    args = ap.parse_args()
    sys.exit(main(keep=args.keep))
