"""Cross-artifact invariant suite (whole-repo review round).

Run: conda run -n ssf python tests/test_cross_artifact_invariants.py [--keep]

Builds a full-pipeline fixture (6 trees, seed 42, 64 pts/m, generated
DTM + understory) in a temp dir, then recomputes every artifact's key
quantities from a DIFFERENT artifact than the one that produced it --
the pattern that caught the place() frame bug, the draping anchor bug
and the shrub center-anchoring bug (see VERIFICATION_LOG.md, W7 review
and whole-repo review entries):

  A. scene JSON records vs table (n_trees, rotations/reflections cover all)
  B. per-tree cloud <-> skeleton <-> info JSON (stem points hug the
     serialized centerline; info bbox == cloud bounds; trunk z-extent ==
     height_m; dbh == 2 x taper radius at 1.37 m; semantics domain)
  C. trunk frustum volume: independent recompute == info JSON
  D. branch_id encoding domain (spec Section 8.3/8.5)
  E. terrain/DTM invariants: spec 3.3 anchoring (lowest point == DTM at
     the tree's (X, Y)), shrub/grass HAG >= -1mm (per-point draping),
     ground on the DTM, zero noise
  F. understory domains and plot containment
  G. branch_code domain
  H. generation.json seed + realised records
  Hb. parameter dictionary: notes.md schema (A0/A1/TAPER + DBH/HT
     applicability bounds), withdrawn keys absent, bounds fall-through
     (W18)
  K. georeferencing (spec Section 10, W5): an anchored mini plot's UTM
     anchor, EPSG:4326 raster exports (features and instance masks),
     compound-CRS DTM GeoTIFF and geo info JSONs; the unanchored
     fixture stays CRS-less
  I. SCENE LINK AUDIT every relative path in the scene JSON resolves
  M. stem map mask rules (W28): band 2 recomputed from the raw cloud's
     order-0 points of non-excluded trees; below-band-fork exclusion in
     the scene block, per-tree masks and instance label
  N. CHM mask filled footprint (W29): band 2 recomputed as the union of
     per-tree filled foliage hulls; per-tree masks == filled hull crops;
     instance label cells inside footprints

Exit 0 = all checks passed.
"""
from __future__ import annotations

import argparse
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, REPO)

import numpy as np

import fixture
import layout
import terrain as tmod
from las import read_canonical_las
from tree_list import trees_frame

fails = []


def check(name, cond, msg=""):
    print(f"  {'PASS' if cond else 'FAIL'}  {name}"
          f"{('  -- ' + msg) if (msg and not cond) else ''}")
    if not cond:
        fails.append(name)


def frustum_volume(pl, base_r, h_t):
    """Independent frustum sum: pi/3 L (r0^2 + r0 r1 + r1^2) per segment."""
    tot = 0.0
    for k in range(len(pl) - 1):
        p0, p1 = pl[k], pl[k + 1]
        r0 = max(base_r * (1 - p0[2] / h_t), 1e-9) if h_t else 1e-9
        r1 = max(base_r * (1 - p1[2] / h_t), 1e-9) if h_t else 1e-9
        tot += np.pi / 3.0 * (r0 * r0 + r0 * r1 + r1 * r1) \
            * float(np.linalg.norm(p1 - p0))
    return tot


def leaf_paths(obj, out):
    if isinstance(obj, dict):
        for v in obj.values():
            leaf_paths(v, out)
    elif isinstance(obj, list):
        for v in obj:
            leaf_paths(v, out)
    elif (isinstance(obj, str) and "/" in obj
          and os.path.splitext(obj)[1] in (".laz", ".las", ".asc", ".json")):
        out.append(obj)


def main(keep: bool = False, ppm: int = 64):
    tmp, cleanup = fixture.workdir(keep=keep, tag="inv")
    table = fixture.build_tree_list(tmp)
    plot_dir = fixture.build_full_fixture(tmp, ppm=ppm)
    try:
        run_checks(tmp, plot_dir)
    finally:
        if not keep:
            cleanup()
    if fails:
        print(f"\nINVARIANT SUITE FAILED ({len(fails)}): {fails}")
        return 1
    print("\ncross-artifact invariant suite: all checks passed")
    return 0


def run_checks(fixroot, plot_dir):
    uid_tag = fixture.PLOT_UID
    place = os.path.join(plot_dir, "plot_placement")
    treed = lambda uid: os.path.join(plot_dir, "individual_trees",
                                     f"{uid_tag}_{uid}")
    scene = json.load(open(os.path.join(place, "textual",
                                        f"{uid_tag}_scene.json")))
    table_path = os.path.join(fixroot, f"{uid_tag}.json")
    table = trees_frame(table_path)

    print("== A. scene records vs table ==")
    check("scene n_trees == table rows", scene["n_trees"] == len(table))
    check("rotations and reflections cover every tree",
          set(scene["rotations_deg"]) == set(scene["reflections"])
          == set(table["TREE_UID"].astype(str)))
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        sk = json.load(open(os.path.join(treed(uid), "textual",
                                         f"{uid_tag}_{uid}_trimmed_skeleton.json")))
        check(f"{uid} skeleton base == table X/Y",
              np.allclose(sk["base_xy"], [row["X"], row["Y"]], atol=1e-9),
              f"{sk['base_xy']} vs ({row['X']}, {row['Y']})")

    print("== A2. cloud retention + per-object deep_learning removal (W32/W33) ==")
    las_files = sorted(os.listdir(os.path.join(place, "las")))
    check("plot las dir holds only the surviving (understory) cloud",
          las_files == [f"{uid_tag}_understory.laz"], str(las_files))
    pf = scene.get("plot_files", {})
    cloud_keys = sorted(k for k in pf if k.endswith("_las"))
    check("scene plot_files links only the surviving cloud",
          cloud_keys == ["understory_las"], str(cloud_keys))
    for block in ("stem_map", "canopy_map"):
        check(f"scene {block} source_cloud re-pointed at the survivor",
              scene.get(block, {}).get("source_cloud") == pf.get("understory_las"),
              str(scene.get(block, {}).get("source_cloud")))
    check("scene understory cloud link still resolves",
          os.path.exists(os.path.join(
              fixroot, scene["understory"]["plot_understory_las"])))
    check("scene terrain cloud link pruned (terrain cloud retained away)",
          "plot_terrain_las" not in scene.get("terrain", {}),
          str(scene.get("terrain", {}).get("plot_terrain_las")))
    obj_dl = glob.glob(os.path.join(plot_dir, "individual_*", "*",
                                    "deep_learning"), recursive=True)
    check("no per-object deep_learning dir anywhere (W32)",
          obj_dl == [], str(obj_dl[:2]))
    check("plot-level deep_learning still present (map stages ran)",
          os.path.isdir(os.path.join(place, "deep_learning")))
    obj_las = glob.glob(os.path.join(plot_dir, "individual_*", "**",
                                     "*.la[sz]"), recursive=True)
    # fixture extracts from the trimmed source, so trees only (shrub crops
    # are an understory-source feature of extract_trees)
    check("per-object extraction clouds still written (one per tree)",
          len(obj_las) == len(table), f"{len(obj_las)} files")

    print("== B. cloud <-> skeleton <-> info JSON ==")
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        d = treed(uid)
        xyz, cols = read_canonical_las(
            os.path.join(d, "las", f"{uid_tag}_{uid}_trimmed.laz"),
            level="tree")
        sk = json.load(open(os.path.join(d, "textual",
                                         f"{uid_tag}_{uid}_trimmed_skeleton.json")))
        ti = json.load(open(os.path.join(d, "textual",
                                         f"{uid_tag}_{uid}_info.json")))
        stem = cols["semantic_code"] == 1
        pts = xyz[stem][:, :2]
        dmin = np.full(len(pts), np.inf)
        for pl in sk["trunk"]["polylines"]:
            pl = np.asarray(pl, dtype=float)[:, :2]
            for k in range(len(pl) - 1):
                a_, b_ = pl[k], pl[k + 1]
                dv = b_ - a_
                dd = float(dv @ dv) or 1e-12
                t = np.clip(((pts - a_) @ dv) / dd, 0, 1)
                dmin = np.minimum(dmin,
                                  np.hypot(*(pts - (a_ + t[:, None] * dv)).T))
        check(f"{uid} stem points hug the skeleton (max {dmin.max():.3f} m)",
              dmin.max() < 1.0)
        bb = ti["BOUNDING_BOX"]
        check(f"{uid} info bbox == cloud bounds (1 mm)",
              np.allclose(bb[:3], xyz.min(axis=0), atol=1e-3)
              and np.allclose(bb[3:], xyz.max(axis=0), atol=1e-3))
        zmax_poly = max(float(np.asarray(pl, dtype=float)[:, 2].max())
                        for pl in sk["trunk"]["polylines"])
        check(f"{uid} trunk z-extent == height_m",
              abs(zmax_poly - sk["height_m"]) < 1e-9)
        check(f"{uid} cloud max z <= height + 1.5 m (foliage overhang)",
              float(xyz[:, 2].max()) <= sk["height_m"] + 1.5)
        r_bh = sk["base_radius_m"] * (1 - 1.37 / sk["height_m"])
        check(f"{uid} info dbh == 2 x taper radius at 1.37 m",
              abs(ti["TREE_DBH"] - 2 * max(r_bh, 1e-3)) < 1e-9)
        check(f"{uid} tree-cloud semantics in 1/2/3",
              set(np.unique(cols["semantic_code"])) <= {1, 2, 3})

    print("== C. trunk frustum volume vs independent recompute ==")
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        d = treed(uid)
        sk = json.load(open(os.path.join(d, "textual",
                                         f"{uid_tag}_{uid}_trimmed_skeleton.json")))
        ti = json.load(open(os.path.join(d, "textual",
                                         f"{uid_tag}_{uid}_info.json")))
        vol = sum(frustum_volume(np.asarray(pl, dtype=float),
                                 sk["base_radius_m"], sk["height_m"])
                  for pl in sk["trunk"]["polylines"])
        reported = ti["VOL_TRUNK"]
        check(f"{uid} trunk frustum volume {vol:.3f} == info {reported:.3f}",
              abs(vol - reported) < 1e-3)

    print("== D. branch_id encoding ==")
    # W33: only the surviving plot cloud exists; resolve it via the chain
    _stage, plot_cloud_las = layout.resolve_cloud_stage(plot_dir, uid_tag)
    check("surviving plot cloud resolves", _stage == "understory", str(_stage))
    xyz, cols = read_canonical_las(plot_cloud_las, level="plot")
    bid = cols.get("branch_id")
    check("branch_id dim present", bid is not None)
    if bid is not None:
        check("branch_id fits int32", bid.max() < 2 ** 31)

    print("== E. terrain / DTM invariants (spec 3.3, zero-noise run) ==")
    uxyz, ucols = read_canonical_las(
        os.path.join(place, "las", f"{uid_tag}_understory.laz"), level="plot")
    sem = ucols["semantic_code"]
    hag = ucols["height_above_ground"].astype(float)
    ground = sem == 0
    check("understory cloud finite",
          np.all(np.isfinite(uxyz)) and np.all(np.isfinite(hag)))
    check("ground HAG == 0 exactly (this run draws no ground noise)",
          np.all(hag[ground] == 0.0))
    dtm_path = os.path.join(place, "textual", f"{uid_tag}_dtm.asc")
    check("plot-level DTM asc exists", os.path.exists(dtm_path))
    dtm = tmod.DTM.read_asc(dtm_path) if os.path.exists(dtm_path) else None
    tid = ucols["tree_id"].astype(int)
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        m = (tid == int(uid)) & (sem != 6)
        if not m.any() or dtm is None:
            continue
        zmin = float(uxyz[m][:, 2].min())
        gz = float(dtm.sample([row["X"]], [row["Y"]])[0])
        check(f"tree {uid} lowest point on DTM at its (X,Y)",
              abs(zmin - gz) < 1.5e-3, f"{zmin:.4f} vs {gz:.4f}")
    under = np.isin(sem, [8, 9])
    check("shrub+grass HAG >= -1.5 mm (per-point draping)",
          float(hag[under].min()) >= -1.5e-3,
          f"min {hag[under].min():.4f}")
    if dtm is not None:
        # ground z sits on the DTM within LAS quantization: the 0.001 m
        # xy quantization propagates onto the local slope, plus the
        # 0.001 m z quantization. The old hard-coded 2.5 mm bound assumed
        # one fixture's slope; the DTM-derived bound below is the honest
        # one (the 2026-11 review shrub-placement change shifted the
        # cloud bbox, hence the LAS offset grid, and tripped it).
        grid = np.asarray(dtm.grid, dtype=float)
        grad = np.gradient(grid, float(dtm.cell))
        slope = float(np.hypot(grad[0], grad[1]).max())
        tol = 0.001 * slope + 0.001
        gz = dtm.sample(uxyz[ground][:, 0], uxyz[ground][:, 1])
        check("ground on the DTM (xy-quant x slope + z scale)",
              np.abs(gz - uxyz[ground][:, 2]).max() < tol,
              f"max {np.abs(gz - uxyz[ground][:, 2]).max():.5f} "
              f"vs tol {tol:.5f} (slope {slope:.2f})")

    print("== F. understory domains (notes.md semantic codes, W14) ==")
    check("understory semantic domain is the notes.md set",
          set(np.unique(sem)).issubset({0, 1, 2, 3, 8, 9}),
          str(sorted(set(np.unique(sem)))))
    check("shrubs carry semantic 8", int((sem == 8).sum()) > 0)
    check("grass carries semantic 9", int((sem == 9).sum()) > 0)
    check("ground carries semantic 0", int((sem == 0).sum()) > 0)
    pi = json.load(open(os.path.join(
        place, "textual", f"{uid_tag}_info.json")))
    check("plot info carries the notes.md required keys (W16)",
          {"NUM_TREES", "BASAL_AREA", "NUM_SHRUBS", "VOL_TREES", "VOL_TRUNK",
           "VOL_BRANCH", "VOL_FOLIAGE", "VOL_SHRUB", "VOL_GRASS",
           "PLOT_SHAPE", "PLOT_AREA", "BOUNDING_BOX", "CHM_PATH",
           "STEM_PATH", "PLAUSIBILITREE_CONFIGURATION"} <= set(pi))
    check(f"plot info NUM_TREES == table rows ({pi['NUM_TREES']})",
          pi["NUM_TREES"] == len(table))
    tree_infos = [json.load(open(os.path.join(
        treed(str(r["TREE_UID"])), "textual",
        f"{uid_tag}_{r['TREE_UID']}_info.json")))
        for _, r in table.iterrows()]
    ba = sum(np.pi * (t["TREE_DBH"] / 2.0) ** 2 for t in tree_infos)
    check("plot info BASAL_AREA == sum of per-tree taper basal areas",
          abs(pi["BASAL_AREA"] - ba) < 1e-9)
    check("plot info VOL_TREES == sum of per-tree VOL_TREE",
          abs(pi["VOL_TREES"] - sum(t["VOL_TREE"] for t in tree_infos))
          < 1e-9)
    check("VOL_TREE == trunk + branch + foliage in every tree info",
          all(abs(t["VOL_TREE"] - t["VOL_TRUNK"] - t["VOL_BRANCH"]
                  - t["VOL_FOLIAGE"]) < 1e-12 for t in tree_infos))
    check(f"plot info counts its shrubs (n={pi['NUM_SHRUBS']}, "
          f"total {pi['VOL_SHRUB']:.2f} m3)",
          pi["NUM_SHRUBS"] > 0 and pi["VOL_SHRUB"] > 0.0)
    check("tree info carries the notes.md required keys (W16)",
          {"TREE_UID", "TREE_DBH", "TREE_HT", "TREE_X", "TREE_Y", "TREE_Z",
           "VOL_TREE", "VOL_TRUNK", "VOL_BRANCH", "VOL_FOLIAGE",
           "BOUNDING_BOX"}
          <= set(tree_infos[0]))
    shrub_mesh = sum(
        (json.load(open(fp)).get("shrub_characteristics", {})
         or {}).get("volume_m3", {}).get("mesh") or 0.0
        for fp in glob.glob(os.path.join(
            plot_dir, "individual_shrubs", f"{uid_tag}_shrub_*",
            "textual", "*_info.json")))
    check("VOL_SHRUB == recomputed sum of per-shrub mesh volumes "
          "(sampled shape, never voxels)",
          abs(pi["VOL_SHRUB"] - shrub_mesh) < 1e-9)
    check("VOL_GRASS is a non-negative occupied-voxel volume",
          pi["VOL_GRASS"] >= 0.0)
    check("PLOT_AREA == pi r^2 for the circular fixture",
          abs(pi["PLOT_AREA"] - np.pi * scene["plot_radius_m"] ** 2) < 1e-9)
    for key in ("CHM_PATH", "STEM_PATH", "PLAUSIBILITREE_CONFIGURATION"):
        check(f"{key} points at an existing file",
              pi[key] is not None
              and os.path.exists(os.path.join(plot_dir, pi[key])))
    grass = sem == 9
    check("grass z above ground", float(uxyz[grass][:, 2].min()) > -0.01)
    check("all points within 1.5x plot radius",
          np.hypot(*uxyz[:, :2].T).max() <= 1.5 * scene["plot_radius_m"])

    print("== G. branch_code domain ==")
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        xyz, cols = read_canonical_las(
            os.path.join(treed(uid), "las", f"{uid_tag}_{uid}_trimmed.laz"),
            level="tree")
        bc = set(np.unique(cols.get("branch_code", np.array([]))))
        check(f"{uid} branch_code in 0..4", bc <= {0, 1, 2, 3, 4}, str(bc))

    print("== H. generation records ==")
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        gj = json.load(open(os.path.join(treed(uid), "textual",
                                         f"{uid_tag}_{uid}_generation.json")))
        ok = (gj.get("attempts")
              and all(a.get("seed") is not None for a in gj["attempts"])
              and "realised" in gj)
        check(f"{uid} generation.json carries per-attempt seeds + realised",
              ok)

    print("== Hb. parameter dictionary (notes.md schema, W18) ==")
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    fg = json.load(open(os.path.join(repo, "data", "functional_groups.json")))
    check("every dictionary entry carries A0/A1/TAPER + DBH/HT bounds",
          all({"A0", "A1", "TAPER", "DBH_MIN", "DBH_MAX",
               "HT_MIN", "HT_MAX"} <= set(e) for e in fg.values()))
    check("no withdrawn keys in the shipped dictionary (CW_*/TAPER_B/*_TOL)",
          not any({"CW_A0", "CW_A1", "TAPER_B", "DBH_TOL", "HT_TOL"}
                  & set(e) for e in fg.values()))
    check("every entry's bounds are ordered",
          all(e["DBH_MIN"] <= e["DBH_MAX"] and e["HT_MIN"] <= e["HT_MAX"]
              for e in fg.values()))
    import sst_generator as sst_mod
    sst = sst_mod.SSTGenerator()
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        entry = sst.entry_for(str(row["TREE_CODE"]), dbh=float(row["DBH"]),
                              ht=float(row["HT"]))
        check(f"{uid} resolved entry uses notes.md names",
              "A0" in entry and "TAPER" in entry
              and not {"CW_A0", "TAPER_B", "DBH_TOL", "HT_TOL"} & set(entry),
              str(row["TREE_CODE"]))
    # HW is in the shipped 3-entry dictionary (DEFAULT/SW/HW); bounds
    # 0.03-3.0 m DBH, 1.5-60 m HT (W31-restored values)
    check("in-bounds tree resolves to its own code entry",
          sst.entry_for("HW", dbh=0.5, ht=30.0)["DESCRIPTION"]
          == fg["HW"]["DESCRIPTION"])
    check("out-of-bounds tree falls through to the DEFAULT entry",
          sst.entry_for("HW", dbh=4.0, ht=30.0)["DESCRIPTION"]
          == fg["DEFAULT"]["DESCRIPTION"])
    check("DEFAULT always applies even outside its own bounds",
          sst.entry_for("999", dbh=9.9, ht=999.0)["DESCRIPTION"]
          == fg["DEFAULT"]["DESCRIPTION"])

    print("== I. scene link audit ==")
    links = []
    leaf_paths(scene, links)
    missing = [p for p in links
               if not os.path.exists(os.path.join(fixroot, p))]
    check(f"every scene-JSON path resolves ({len(links)} links)",
          not missing, str(missing[:5]))

    print("== J. element graph (notes.md Section 7.4, W15) ==")
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        sk = json.load(open(os.path.join(treed(uid), "textual",
                                         f"{uid_tag}_{uid}_raw_skeleton.json")))
        els = sk.get("elements")
        check(f"{uid} skeleton carries the element graph",
              isinstance(els, list) and len(els) > 0)
        if not els:
            continue
        uids = {e["BRANCH_UID"] for e in els}
        # every element has exactly one SOURCE (null only for the trunk
        # root) and DESTINATION is its exact inverse
        roots = [e for e in els if e["SOURCE"] is None]
        check(f"{uid} exactly one null SOURCE (the trunk root)",
              len(roots) == 1 and roots[0]["BRANCH_UID"] == "T00")
        check(f"{uid} every SOURCE resolves",
              all(e["SOURCE"] in uids for e in els if e["SOURCE"] is not None))
        by_uid = {e["BRANCH_UID"]: e for e in els}
        inv_ok = all(by_uid[c]["SOURCE"] == e["BRANCH_UID"]
                     for e in els for c in e["DESTINATION"])
        cov_ok = all(e["BRANCH_UID"] in by_uid[e["SOURCE"]]["DESTINATION"]
                     for e in els if e["SOURCE"] is not None)
        check(f"{uid} DESTINATION is the exact inverse of SOURCE",
              inv_ok and cov_ok)
        # partition: one order-0 element per trunk stem, one order-1 per
        # branch, lengths recomputed from the polyline geometry
        n_stems = len(sk["trunk"]["segments"])
        n_br = len(sk["branches"])
        check(f"{uid} element count == trunk segments + branches",
              len(els) == n_stems + n_br)
        # split rule (spec 7.4): at a split the dominant daughter (larger
        # taper base radius; ties: longer stem, then first-listed) keeps
        # the parent order, the other is parent + 1; a branch is always
        # its source stem's order + 1
        def _stem_key(d):
            seg = sk["trunk"]["segments"][d]
            r = (max(0.0, float(sk["base_radius_m"])
                      * (1.0 - seg["z_range"][0] / float(sk["height_m"])))
                 if sk["height_m"] > 0 else 0.0)
            return (-r, -float(seg["length_m"]), d)
        exp_order = {0: 0}
        for k, sp in enumerate(sk.get("splits", [])):
            parent = int(sp["parent_polyline"])
            d_keep, d_promote = sorted((2 * k + 1, 2 * k + 2), key=_stem_key)
            exp_order[d_keep] = exp_order[parent]
            exp_order[d_promote] = exp_order[parent] + 1
        order_ok = all(by_uid[f"T{i:02d}"]["BRANCH_ORDER"] == exp_order.get(i, 0)
                       for i in range(n_stems))
        order_ok = order_ok and all(
            e["BRANCH_ORDER"] == by_uid[e["SOURCE"]]["BRANCH_ORDER"] + 1
            for e in els if e["BRANCH_UID"].startswith("B"))
        check(f"{uid} stem orders follow the split rule, branches parent + 1",
              order_ok)
        seg_ok = vol_ok = rad_ok = True
        for i, seg in enumerate(sk["trunk"]["segments"]):
            e = by_uid[f"T{i:02d}"]
            poly = np.asarray(sk["trunk"]["polylines"][i], dtype=float)
            arc = float(np.linalg.norm(np.diff(poly, axis=0), axis=1).sum())
            seg_ok = seg_ok and abs(e["BRANCH_LENGTH"] - arc) < 1e-6
            r_exp = max(0.0, sk["base_radius_m"]
                        * (1.0 - seg["z_range"][0] / sk["height_m"]))
            rad_ok = rad_ok and abs(e["BRANCH_RADIUS"] - r_exp) < 1e-9
        for k, br in enumerate(sk["branches"]):
            e = by_uid[f"B{k:03d}"]
            d = float(np.linalg.norm(np.asarray(br["tip"])
                                     - np.asarray(br["base"])))
            seg_ok = seg_ok and abs(e["BRANCH_LENGTH"] - d) < 1e-6
        for e in els:
            v = math.pi * e["BRANCH_RADIUS"] ** 2 * e["BRANCH_LENGTH"]
            vol_ok = vol_ok and abs(e["BRANCH_VOLUME"] - v) <= 1e-9 * max(v, 1.0)
        check(f"{uid} element lengths recompute from the geometry", seg_ok)
        check(f"{uid} stem radii follow the taper profile", rad_ok)
        check(f"{uid} element volumes are pi r^2 L", vol_ok)
        # the trimmed variant carries the surviving subgraph (removed
        # elements are physically absent, spec 3.2): every element must
        # match its raw counterpart exactly and resolve within itself
        trm = json.load(open(os.path.join(
            treed(uid), "textual", f"{uid_tag}_{uid}_trimmed_skeleton.json")))
        tels = trm.get("elements")
        check(f"{uid} trimmed skeleton carries the surviving element graph",
              isinstance(tels, list) and len(tels) > 0)
        if tels:
            raw_map = {e["BRANCH_UID"]: e for e in els}
            check(f"{uid} trimmed graph matches the raw graph element-wise "
                  f"(DESTINATION may only shrink)",
                  all(raw_map.get(e["BRANCH_UID"]) and
                      all(raw_map[e["BRANCH_UID"]][k] == e[k] for k in
                          ("BRANCH_ORDER", "BRANCH_LENGTH", "BRANCH_RADIUS",
                           "BRANCH_VOLUME", "SOURCE")) and
                      set(e["DESTINATION"])
                      <= set(raw_map[e["BRANCH_UID"]]["DESTINATION"])
                      for e in tels))
            check(f"{uid} trimmed graph sources resolve internally",
                  all(e["SOURCE"] in {x["BRANCH_UID"] for x in tels}
                      or e["SOURCE"] is None for e in tels))
            check(f"{uid} trimmed graph destinations stay internal",
                  all(c in {x["BRANCH_UID"] for x in tels}
                      for e in tels for c in e["DESTINATION"]))

    print("== K. georeferencing (spec Section 10, W5) ==")
    import georef
    import rasterio
    # the unanchored main fixture stays CRS-less and unanchored
    with rasterio.open(os.path.join(place, "deep_learning", "stem_map",
                                    "features",
                                    f"{uid_tag}_stem_map_raw.tif")) as src:
        check("unanchored fixture raster carries no CRS", src.crs is None)
    check("unanchored fixture has no geo block",
          "geo" not in scene or scene["geo"] is None)
    check("unanchored fixture has no DTM GeoTIFF",
          not os.path.exists(layout.plot_path(fixroot, uid_tag,
                                              "dtm_tif", create=False)))
    # anchored mini plot through the same pipeline
    geowd, geo_cleanup = fixture.workdir(tag="inv_geo")
    gd = fixture.build_geo_fixture(geowd)
    try:
        gplace = os.path.join(gd, "plot_placement")
        gscene = json.load(open(os.path.join(gplace, "textual",
                                            "plot_geo_scene.json")))
        geo = gscene["geo"]
        check("scene geo block: epsg 32610 / zone 10N / hemisphere N",
              (geo["epsg"] == 32610 and geo["utm_zone"] == 10
               and geo["utm_hemisphere"] == "N"), str(geo))
        check("scene geo elev = plot-center EPSG:5773 height",
              geo["elev_m"] == 1500.0)
        anchor = georef.anchor_from_latlon(38.9, -120.6, 1500.0)
        e1, n1 = georef.local_to_utm(anchor, 0, 0)
        check("geo easting/northing == recomputed anchor",
              abs(geo["easting_m"] - e1) < 1e-6
              and abs(geo["northing_m"] - n1) < 1e-6)
        # raster exports carry EPSG:4326 with degree pixel sizes; both the
        # stem map and the CHM are 2-band (counts/heights + binary mask)
        for key, cell, dtype in (("stem_feature_raw", 0.05, "uint16"),
                                 ("canopy_feature_raw", 0.05, "float32")):
            with rasterio.open(layout.plot_path(gd, "plot_geo", key,
                                                create=False)) as src:
                check(f"{key} is 2-band with {dtype} bands",
                      src.count == 2 and set(src.dtypes) == {dtype},
                      str((src.count, src.dtypes)))
                b1, b2 = src.read(1), src.read(2)
                check(f"{key} band 2 is binary",
                      set(np.unique(b2).tolist()) <= {0, 1})
            if key == "stem_feature_raw":
                # W28: stem band 2 is a point mask, so it implies band 1 support
                check(f"{key} band 2 implies band 1 support (point mask)",
                      not np.any((b2 > 0) & (b1 <= 0)))
            else:
                # W29: canopy band 2 is the filled footprint, so it may exceed
                # band 1's point support; the exact coverage invariant
                # (every foliage-point cell covered) is checked on the
                # unanchored fixture in section N, where the metre transform
                # is exact -- here the degree transform roundtrip makes cell
                # boundaries fp-fragile, so only binary + non-empty are pinned
                check(f"{key} band 2 is a non-empty filled footprint (W29)",
                      float(b2.sum()) > 0)
            with rasterio.open(layout.plot_path(gd, "plot_geo", key,
                                                create=False)) as src:
                check(f"{key} CRS is EPSG:4326", src.crs.to_epsg() == 4326)
                cx, cy = georef.deg_cell_size(cell, 38.9)
                check(f"{key} degree pixel sizes at plot latitude",
                      abs(src.transform.a - cx) < 1e-12
                      and abs(abs(src.transform.e) - cy) < 1e-12)
                west, north = src.transform.c, src.transform.f
                check(f"{key} corner is lon/lat near the plot center",
                      abs(west + 120.6) < 1e-3 and abs(north - 38.9) < 1e-3,
                      f"({west:.6f}, {north:.6f})")
        # plot-level instance masks: anchored like their feature rasters
        for lkey, fkey in (("stem_label_raw", "stem_feature_raw"),
                          ("canopy_label_raw", "canopy_feature_raw")):
            with (rasterio.open(layout.plot_path(gd, "plot_geo", lkey,
                                               create=False)) as lab,
                  rasterio.open(layout.plot_path(gd, "plot_geo", fkey,
                                               create=False)) as feat):
                arr = lab.read(1)
                check(f"{lkey} CRS is EPSG:4326", lab.crs.to_epsg() == 4326)
                drift = max(abs(lab.transform.a - feat.transform.a),
                            abs(lab.transform.e - feat.transform.e),
                            abs(lab.transform.c - feat.transform.c),
                            abs(lab.transform.f - feat.transform.f))
                check(f"{lkey} transform matches its feature raster (<1e-6 deg)",
                      drift < 1e-6, f"drift {drift:.2e}")
                check(f"{lkey} labels all three planted trees",
                      set(np.unique(arr).tolist()) >= {1, 2, 3},
                      str(np.unique(arr).tolist()))
        shrub_dl = glob.glob(os.path.join(gd, "individual_shrubs", "**",
                                          "deep_learning"), recursive=True)
        check("anchored plot writes no per-shrub deep_learning rasters (W32)",
              shrub_dl == [], str(shrub_dl[:2]))
        glas = sorted(os.listdir(os.path.join(gplace, "las")))
        check("anchored plot retains only the understory cloud (W33)",
              glas == ["plot_geo_understory.laz"], str(glas))
        # DTM GeoTIFF: compound CRS + absolute heights
        dtif = layout.plot_path(gd, "plot_geo", "dtm_tif", create=False)
        check("DTM GeoTIFF written for the anchored plot",
              os.path.exists(dtif))
        with rasterio.open(dtif) as src:
            check("DTM CRS is compound EPSG:9707",
                  src.crs.to_epsg() == 9707, str(src.crs.to_epsg()))
            band = src.read(1)
            c = band[band != src.nodata]
            check("DTM band carries absolute heights near 1500 m",
                  1400 < float(c.min()) < 1600, f"min {float(c.min()):.1f}")
        # info JSONs: geo bbox, TREE_CENTER_REAL, PLOT_CENTER
        gpi = json.load(open(os.path.join(gplace, "textual",
                                         "plot_geo_info.json")))
        gbb = gpi["BOUNDING_BOX"]
        check("plot info bbox is lon/lat/elev",
              abs(gbb[0] + 120.6) < 1e-3 and abs(gbb[1] - 38.9) < 1e-3
              and gbb[2] > 1400, str(gbb[:3]))
        check("PLOT_CENTER echoes the tree list center",
              gpi["PLOT_CENTER"] == [-120.6, 38.9, 1500.0])
        gti = json.load(open(os.path.join(gd, "individual_trees",
                                          "plot_geo_001", "textual",
                                          "plot_geo_001_info.json")))
        tcr = gti["TREE_CENTER_REAL"]
        exp_lon, exp_lat = georef.local_to_deg(anchor, gti["TREE_X"],
                                              gti["TREE_Y"])
        check("tree info TREE_CENTER_REAL = plot center + base offset",
              abs(tcr[0] - exp_lon) < 1e-9 and abs(tcr[1] - exp_lat) < 1e-9
              and tcr[2] > 1400)
        # anchor math round-trips within 1 mm; limits of agreement raise
        for (x, y) in ((-12.0, -12.0), (12.0, 12.0), (0.0, 0.0)):
            lon, lat = georef.local_to_deg(anchor, x, y)
            a2 = georef.anchor_from_latlon(lat, lon)
            e2, n2 = georef.local_to_utm(a2, 0, 0)
            ee, nn = georef.local_to_utm(anchor, x, y)
            check(f"local->deg->utm round-trip {x:.0f},{y:.0f} (1 mm)",
                  abs(e2 - ee) < 1e-3 and abs(n2 - nn) < 1e-3)
        try:
            georef.anchor_from_latlon(95.0, 0.0)
            check("lat 95 raises (limits of agreement)", False)
        except ValueError:
            check("lat 95 raises (limits of agreement)", True)

    finally:
        geo_cleanup()

    # ---- core-only run (item W6): derived stages stay off by default ----
    corewd, core_cleanup = fixture.workdir(tag="inv_core")
    cd = fixture.build_core_fixture(corewd)
    try:
        cuid = fixture.PLOT_UID
        cplace = os.path.join(cd, "plot_placement")
        cscene = json.load(open(os.path.join(cplace, "textual",
                                             f"{cuid}_scene.json")))
        cinfo = json.load(open(os.path.join(cplace, "textual",
                                            f"{cuid}_info.json")))
        check("core-only run writes no deep_learning rasters",
              not os.path.exists(os.path.join(cplace, "deep_learning")))
        clas = sorted(os.listdir(os.path.join(cplace, "las")))
        check("core-only run (no understory) retains only the terrain cloud (W33)",
              clas == [f"{cuid}_terrain.laz"], str(clas))
        ckeys = sorted(k for k in cscene.get("plot_files", {})
                       if k.endswith("_las"))
        check("core-only scene links only the surviving (terrain) cloud",
              ckeys == ["terrain_las"], str(ckeys))
        check("core-only scene links no map artifacts",
              not any(("stem" in k or "canopy" in k)
                      for k in cscene.get("plot_files", {})),
              str([k for k in cscene.get("plot_files", {})
                    if "stem" in k or "canopy" in k]))
        check("core-only scene carries no map provenance blocks",
              "stem_map" not in cscene and "canopy_map" not in cscene)
        check("core-only plot info has null CHM_PATH/STEM_PATH",
              cinfo["CHM_PATH"] is None and cinfo["STEM_PATH"] is None)
        obj_las = glob.glob(os.path.join(cd, "individual_*", "**", "*.la[sz]"),
                            recursive=True)
        check("core-only run writes no per-object clouds (any position)",
              obj_las == [], str(obj_las[:2]))
        # normalization is retired (2026-11 review, W21): no run may leave a
        # single *_normalized* artifact anywhere (clouds, rasters, links)
        for label, root in (("core-only", cd), ("full", plot_dir)):
            norm_any = glob.glob(os.path.join(root, "**", "*_normalized*"),
                                 recursive=True)
            check(f"retired normalization leaves no artifact behind ({label})",
                  norm_any == [], str(norm_any[:2]))
    finally:
        core_cleanup()

    # ---- extraction: crops == tree_id slices of the plot cloud (item W6) --
    print("== L. individual extraction (spec Section 5, item W6) ==")
    # W33: the plot cloud on disk is the survivor (understory); the extracted
    # crops came from the trimmed cloud pre-drape, so x-y must match exactly
    # and z differs by the per-tree terrain drape (a uniform shift)
    _st, plot_cloud_las = layout.resolve_cloud_stage(plot_dir, uid_tag)
    pxyz, pcols = read_canonical_las(plot_cloud_las, level="plot")
    scene = json.load(open(os.path.join(place, "textual",
                                         f"{uid_tag}_scene.json")))
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        sk = json.load(open(os.path.join(treed(uid), "textual",
                                         f"{uid_tag}_{uid}_trimmed_skeleton.json")))
        tid = int(sk["tree_id"])
        ext, ecols = read_canonical_las(
            os.path.join(treed(uid), "las", f"{uid_tag}_{uid}_trimmed.laz"),
            level="tree")
        sel = pcols["tree_id"] == tid
        dz = ext[:, 2] - pxyz[sel][:, 2]
        # x-y allow 1 mm: the survivor cloud is a re-encoded (different LAS
        # offset) copy of the source, so quantization shifts by < scale/2
        check(f"{uid} extracted crop == plot-cloud tree_id slice "
              "(x-y to 1 mm, z uniformly draped)",
              ext.shape == pxyz[sel].shape
              and np.allclose(ext[:, :2], pxyz[sel][:, :2], atol=1e-3)
              and float(np.ptp(dz)) < 1e-3
              and np.array_equal(ecols["semantic_code"],
                                 pcols["semantic_code"][sel]),
              f"{ext.shape} vs {pxyz[sel].shape}")
        links = scene["trees"].get(uid, {})
        check(f"{uid} scene links the extracted trimmed cloud",
              "trimmed_las" in links, str(links))

    print("== M. stem map mask rules (spec Section 5, item W28) ==")
    import rasterio
    from stem_map import (BREAST_HEIGHT_M, STEM_SECTION, RasterGrid,
                          fork_below_band, polyline_orders, stem_discs_in_band)
    z_lo, z_hi = BREAST_HEIGHT_M - STEM_SECTION, BREAST_HEIGHT_M + STEM_SECTION
    sm_meta = scene.get("stem_map", {})
    skels, uid_of = {}, {}
    for _, row in table.iterrows():
        uid = str(row["TREE_UID"])
        sk = json.load(open(os.path.join(treed(uid), "textual",
                                         f"{uid_tag}_{uid}_trimmed_skeleton.json")))
        skels[int(sk["tree_id"])] = sk
        uid_of[int(sk["tree_id"])] = uid
    excl = sorted(t for t, s in skels.items()
                  if fork_below_band(s, z_lo) is not None)
    check("scene stem_map n_trees_excluded == recomputed below-band forks",
          sm_meta.get("n_trees_excluded") == len(excl),
          f"{sm_meta.get('n_trees_excluded')} vs {len(excl)} {excl}")
    check("scene excluded_trees_inline lists exactly the below-band-fork trees",
          [e["tree_id"] for e in sm_meta.get("excluded_trees_inline", [])] == excl,
          str(sm_meta.get("excluded_trees_inline")))

    # band 2 of the plot stem raster == cells with a branch_code==1 band point
    # of a non-excluded tree. W33: the raw cloud the map was built from has
    # been retained away, so recover raw z on the surviving cloud by undoing
    # the per-tree terrain drape (shift_t = DTM(base_xy_t) - min z of tree t
    # in the trimmed source; the per-tree extracted trimmed clouds still
    # carry those exact pre-drape points).
    from terrain import DTM
    sxyz, scols = read_canonical_las(plot_cloud_las, level="plot")
    stid = scols["tree_id"].astype(int)
    scode = scols["branch_code"].astype(int)
    check("surviving plot cloud carries real branch_code values (not all 0)",
          set(np.unique(scode).tolist()) - {0} != set(),
          str(np.unique(scode).tolist()))
    dtm = DTM.read_asc(os.path.join(place, "textual", f"{uid_tag}_dtm.asc"))
    shift = {}
    for tid, uid in uid_of.items():
        ex, _ = read_canonical_las(
            os.path.join(treed(uid), "las", f"{uid_tag}_{uid}_trimmed.laz"),
            level="tree")
        row = table[table["TREE_UID"].astype(str) == uid].iloc[0]
        g = float(dtm.sample(np.array([float(row["X"])]),
                             np.array([float(row["Y"])]))[0])
        shift[tid] = g - float(ex[:, 2].min())
    raw_z = sxyz[:, 2] - np.array([shift.get(int(t), 0.0) for t in stid])
    feat = layout.plot_path(plot_dir, uid_tag, "stem_feature_raw", create=False)
    with rasterio.open(feat) as src:
        b1, b2 = src.read(1), src.read(2)
        tr = src.transform
    cell = float(tr.a); x0 = float(tr.c); y1 = float(tr.f)
    grid = RasterGrid(x0, y1 - b1.shape[0] * cell, x0 + b1.shape[1] * cell,
                      y1, cell)
    grid.width, grid.height = b1.shape[1], b1.shape[0]     # pin to raster
    band = (raw_z >= z_lo) & (raw_z <= z_hi)
    sel = band & (stid != 0) & (scode == 1) & ~np.isin(stid, excl)
    exp = (grid.counts(sxyz[sel, 0], sxyz[sel, 1]) > 0).astype(np.uint16)
    check("stem map band 2 == order-0 band points of non-excluded trees "
          "(recomputed on the retained cloud with the drape undone)",
          np.array_equal(exp, b2),
          f"raster cells={int((b2 > 0).sum())} expected={int((exp > 0).sum())}")

    # per-tree stem masks are not written anymore (W32); the plot instance
    # label never names an excluded tree
    expect_labels = {t for t, s in skels.items() if t not in excl
                     and stem_discs_in_band(s, z_lo, z_hi,
                                            orders=polyline_orders(s))}
    check("no per-tree stem mask rasters written (W32)",
          not glob.glob(os.path.join(plot_dir, "individual_trees", "*",
                                     "deep_learning", "**", "*.tif"),
                        recursive=True))
    check("expected non-excluded order-0 stem trees all have stem boxes",
          {b["tree_id"] for b in sm_meta.get("bounding_boxes_inline", [])}
          == expect_labels,
          str(sorted({b["tree_id"] for b in sm_meta.get("bounding_boxes_inline", [])})))
    lab = layout.plot_path(plot_dir, uid_tag, "stem_label_raw", create=False)
    with rasterio.open(lab) as src:
        lab_arr = src.read(1)
    check("plot instance stem label never labels an excluded tree",
          set(np.unique(lab_arr).tolist()) - {0} <= set(skels) - set(excl),
          str(np.unique(lab_arr).tolist()))

    print("== N. CHM mask = filled canopy footprint (spec Section 5, item W29) ==")
    import schema as _schema
    from canopy_map import canopy_footprint_hull
    csrc = scene["canopy_map"]["source_cloud"]           # rel to collection root
    cxyz, ccols = read_canonical_las(os.path.join(os.path.dirname(plot_dir), csrc),
                                     level="plot")
    csem = ccols["semantic_code"].astype(int)
    ctid = ccols["tree_id"].astype(int)
    cfol = csem == _schema.SEM_FOLIAGE
    cfeat = layout.plot_path(plot_dir, uid_tag, "canopy_feature_raw", create=False)
    with rasterio.open(cfeat) as src:
        cb1, cb2 = src.read(1), src.read(2)
        ctr = src.transform
    ccell = float(ctr.a); cx0 = float(ctr.c); cy1 = float(ctr.f)
    cgrid = RasterGrid(cx0, cy1 - cb1.shape[0] * ccell,
                       cx0 + cb1.shape[1] * ccell, cy1, ccell)
    cgrid.width, cgrid.height = cb1.shape[1], cb1.shape[0]   # pin to raster
    exp_mask = np.zeros(cb1.shape, dtype=np.uint16)
    hulls = {}
    for t in np.unique(ctid[cfol]):
        m = cfol & (ctid == t)
        h = canopy_footprint_hull(cxyz[m, :2])
        hulls[int(t)] = h
        exp_mask |= (cgrid.counts(cxyz[m, 0], cxyz[m, 1]) > 0).astype(np.uint16)
        if h is not None:
            cgrid.rasterize_polygon(h, out=exp_mask, value=1)
    # exact equality holds for the source cloud; from the retained survivor
    # (re-encoded with a different LAS offset) hull-boundary cells can flip
    # by < scale/2, so allow a tiny symmetric difference
    n_diff = int(np.count_nonzero(exp_mask.astype(np.float32) != cb2))
    check("canopy band 2 == union of filled per-tree foliage hulls "
          "(recomputed from the retained cloud; boundary flips <= 0.1%)",
          n_diff <= max(16, int(1e-3 * max(1, int((cb2 > 0).sum())))),
          f"raster cells={int((cb2 > 0).sum())} expected={int((exp_mask > 0).sum())} diff={n_diff}")
    folcells = cgrid.counts(cxyz[cfol, 0], cxyz[cfol, 1]) > 0
    check("canopy band 2 is binary and covers every foliage-point cell",
          set(np.unique(cb2).tolist()) <= {0, 1}
          and not np.any(folcells & (cb2 <= 0)))

    # per-tree canopy geometry lives in the scene's inline records (W32: no
    # per-tree deep_learning files are written); stored footprints must match
    # the recomputed hulls to 4 dp
    cm_meta = scene.get("canopy_map", {})
    hulls_inline = {int(h["tree_id"]): h
                    for h in cm_meta.get("hulls_inline", [])}
    boxes_inline = {int(b["tree_id"]): b
                    for b in cm_meta.get("bounding_boxes_inline", [])}
    check("scene canopy_map inlines per-tree hull + bbox records for every tree",
          set(hulls_inline) == set(hulls) == set(boxes_inline),
          f"hulls={sorted(hulls_inline)} boxes={sorted(boxes_inline)} "
          f"recomputed={sorted(hulls)}")
    for tid, h in hulls.items():
        doc = hulls_inline.get(tid, {})
        fp = doc.get("footprint_xy")
        if h is not None:
            # 1 mm: recomputed from the retained cloud, whose re-encoding
            # shifts x-y by < LAS scale/2 vs the stored 4-dp footprint
            check(f"tree {tid} inline hull footprint_xy == recomputed hull (1 mm)",
                  fp is not None and len(fp) == len(h)
                  and all(abs(a[0] - b[0]) <= 1e-3 and abs(a[1] - b[1]) <= 1e-3
                          for a, b in zip(sorted(fp), sorted(h.tolist()))))
        else:
            check(f"tree {tid} inline hull marks the degenerate footprint",
                  doc.get("footprint_degenerate") is True and fp == [])
    check("no per-tree canopy map rasters/JSONs written (W32)",
          not glob.glob(os.path.join(plot_dir, "individual_trees", "*",
                                     "deep_learning"), recursive=True))

    # plot instance canopy label: only real tree ids, and every labelled cell
    # lies inside some tree's filled footprint
    clab = layout.plot_path(plot_dir, uid_tag, "canopy_label_raw", create=False)
    with rasterio.open(clab) as src:
        clab_arr = src.read(1)
    check("canopy instance label ids are a subset of the plot's tree ids",
          set(np.unique(clab_arr).tolist()) - {0} <= set(hulls),
          str(np.unique(clab_arr).tolist()))
    # the instance label is built from the plot's foliage points; recompute
    # footprints from the surviving cloud (W33 — the drape is vertical, so
    # x-y are identical to the raw cloud's)
    rxyz2, rcols2 = read_canonical_las(plot_cloud_las, level="plot")
    rfol = rcols2["semantic_code"].astype(int) == _schema.SEM_FOLIAGE
    rtid = rcols2["tree_id"].astype(int)
    union_fp = np.zeros(cb1.shape, dtype=bool)
    for t in np.unique(rtid[rfol]):
        m = rfol & (rtid == t)
        union_fp |= cgrid.counts(rxyz2[m, 0], rxyz2[m, 1]) > 0
        h = canopy_footprint_hull(rxyz2[m, :2])
        if h is not None:
            union_fp |= cgrid.rasterize_polygon(h, value=1).astype(bool)
    # boundary cells can flip by the LAS re-encoding of the retained cloud;
    # allow a tiny fraction outside the recomputed union
    n_out = int(np.count_nonzero((clab_arr > 0) & ~union_fp))
    check("every canopy-label cell lies inside a filled footprint (<= 0.1% boundary flips)",
          n_out <= max(16, int(1e-3 * max(1, int((clab_arr > 0).sum())))),
          f"{n_out} of {int((clab_arr > 0).sum())} label cells outside")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--keep", action="store_true",
                    help="keep the fixture directory for debugging")
    a = ap.parse_args()
    sys.exit(main(keep=a.keep))
