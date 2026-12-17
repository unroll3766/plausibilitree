# Check Log

Running log of unique checks, per the global agent rules. One to three
lines per entry: date, what was verified, command/method, actual result.
Re-entries only when behavior changes. Long-form narrative lives in
`VERIFICATION_LOG.md`; this file is the short pool.

- 2026-11-07 — FIA tree-list CSV/JSON equivalence (W17): `fia_helper.py`
  twice on CA_TREE_SMALL.csv (seed 42, r 20) in both formats, then
  `assert_frame_equal` on loaded trees + plot fields via report sidecar —
  exit 0, 111 trees, geometry+center identical; CSV column order differs
  (Z canonical position), content identical.
- 2026-11-07 — CSV float round-trip must be exact: pandas' default fast
  parser was 1 ULP off on 17-sig-digit values (DBH 46 in -> 1.1684 vs
  1.1683999999999999); loader fixed with `float_precision="round_trip"`,
  proven by exact `==` of all 111 `tree_requests` from CSV vs JSON — pass.
- 2026-11-07 — W17 regression run: `conda run -n ssf python
  tests/run_all.py` — exit 0, all suites passed.
- 2026-11-07 — W19 rotation grid: `assemble_plot` across seeds 2000-2007 —
  every recorded rotation a multiple of 30 deg in [0,360), all 12
  orientations occur; promoted into the standing suite (placement §7).
- 2026-11-07 — W19 regression: check.py exit 0; tests/run_all.py exit 0
  (both suites, renamed flags exercised end-to-end: stem/canopy maps at
  5 cm, terrain DTM 0.25, 45-shrub understory).
- 2026-11-07 — Shrub volume JSON schema: per-shrub *_volume.json after the
  invariant-suite run (--keep) carries volume_m3 {primitive, mesh} only —
  voxel key and voxel_volume_params absent (sampled-shape rule).
- 2026-11-07 — W19 review pass: rotation-grid assertion (25 deg rejected
  with the explicit message, 90 deg accepted); stem/canopy/terrain CLIs
  list the new flags; understory CLI has no occupied-voxel refs; replicate
  sidecar round-trip executed (dtm_resolution key) through a full
  run_pipeline on a legacy SST replicate (1 ok, exit 0); scene JSON
  records rotation_step_deg 30.0 with rotations on the grid.
- 2026-11-07 — W14 semantic codes (notes.md values): schema 0 ground
  (doubles as "no class needed"; no separate unassigned/noise codes —
  LAS classification handles them), 8 shrub, 9 grass; check.py exit 0;
  tests/run_all.py exit 0 with new standing invariants (understory
  domain subset {0,1,2,3,8,9}, shrubs=8, grass=9, ground=0); observed
  plot cloud reads semantic_code=[0,1,2,3,8,9].
- 2026-11-07 — W14 review pass: found+fixed two stale-code bugs the suites
  don't cover — colorize_plot (ground 6/grass 5/shrub 4 masks; now schema
  constants) and scene_editor SEM_COLORS/SEM_NAMES (4/5/6 keys; now
  schema constants). Colorize executed on a kept fixture: grass 61,263
  grey, ground 21,357 black, woody brown, shrub/foliage randomized
  (101,578 pts). re-run tests/run_all.py exit 0 (119 PASS).
- 2026-11-07 — W15 element graph: suite section J (60 checks) re-derives
  the graph from the polyline skeleton independent of the writer
  (root/reciprocity/partition/lengths/radii/volumes; fixture includes a
  fork tree) — exit 0; cascade-forced builds (SPLIT_PROB=1, num_splits 2
  and 3: 5- and 7-stem trees, granddaughter chains) hold reciprocity and
  acyclicity; run_all.py exit 0, 179 PASS total, same-seed fixture values
  unchanged (rng-neutral treesim additions).
- 2026-11-07 — Trim-record removal (owner ruling): placement suite section 8
  forces heavy collisions (8,430 -> 2,067 pts) — no collision log/removal
  counts in scene, no node_trimmed/trim_summary/"trimmed" in trimmed
  skeletons, surviving graph matches raw element-wise (DESTINATION subset),
  branch lists shrink — all PASS; cross suite J restated to subset
  semantics; colliding two-tree plot through the full pipeline: info
  volumes single-valued, scene clean (exit 0); shrub totals check added
  (n>0, mesh volume>0) pinning the shrub_index bug fix; run_all 210 PASS.
- 2026-11-07 — Trim-removal review pass: consumer grep clean (no code reads
  the removed fields; only the suite's ban-list names remain); cut-geometry
  probe on 4 forced-collision trees (seed 5, frac 45): every surviving
  polyline run is a contiguous span of the raw stem's edge lengths
  (tree 001 trunk 52.93 -> 50.60 m across 7 runs; graph 174 -> 7),
  subsets internally consistent; branch_order las_field doc drift fixed
  (real field is branch_code); re-run run_all.py exit 0, 210 PASS.
- 2026-11-10 — W16 info-JSON schema: build_info emits notes.md top-level
  fields (plot NUM_TREES/BASAL_AREA/NUM_SHRUBS/VOL_*/PLOT_SHAPE/PLOT_AREA/
  CHM_PATH/STEM_PATH/PLAUSIBILITREE_CONFIGURATION; tree TREE_UID/DBH/HT/
  X/Y/Z/VOL_*), BOUNDING_BOX as 6 floats, FOLIAGE_VOXEL/GRASS_VOXEL split
  (--foliage-voxel/--grass-voxel/--voxel-threshold, run_pipeline wired) —
  run_all.py exit 0 (221 PASS, 0 FAIL); invariant suite re-derives
  BASAL_AREA, VOL_TREES, VOL_SHRUB (per-shrub mesh sum), PLOT_AREA and
  resolves CHM/STEM/config paths.
- 2026-11-10 — W16 review pass: consumer grep clean (no code reads the old
  tree_characteristics/vegetation_characteristics nestings or dict-style
  bbox from info JSONs; terrain/understory reads are canopy_bbox_json's own
  schema); the committed examples/plot_demo still predated W14/W19/trim
  removal (old semantic codes 4/5/6, raw/trimmed volume pairs) —
  regenerated with the README command (seed 42, exit 0): normalize reports
  codes [0,1,2,3,8,9], no trim-record markers in scene/skeletons (only the
  raw/trimmed cloud-pair paths), VOL_SHRUB == per-shrub mesh sum, plot
  info sums == per-tree values, paths resolve; new flags on build_info
  --help.
- 2026-11-10 — W18 parameter dictionary: data/functional_groups.json uses
  A0/A1/TAPER + DBH/HT applicability bounds; resolution falls through on
  out-of-bounds sizes (DEFAULT last resort); tolerance keys withdrawn;
  legacy CSV/JSON rename at load. run_all.py exit 0 (233 PASS); invariant
  suite section Hb asserts the schema + fall-through. Demo regen with the
  same seed: byte-identical LAZ/TIF/skeleton/scene/info artifacts — rename
  numerically inert (only generation.json timestamps moved, reverted).
- 2026-11-10 — W18 review pass: resolution probes (202→DF in bounds; out of
  bounds → DEFAULT; key-only ignores bounds; unknown → DEFAULT); legacy CSV
  with CW_* / TAPER_B and no bounds renames to A0/A1/TAPER and applies
  unlimited; param_editor headless load+sample works (A0 allometry,
  TAPER extrapolation); fia_helper.crown_width vector fallback to DEFAULT.
  Found+fixed: entry_for was missing from the GeneratorModule contract
  (core calls it; only SST implemented it) — added to the abstract class
  and spec 7.1. check.py + run_all.py exit 0 (233 PASS).
- 2026-11-10 — Full-repo pass: git clean (main ahead 9, nothing pushed);
  check.py + run_all.py exit 0 (233 PASS). Spec section markers vs
  register cross-checked: 7.4's [partial] was stale (W15 closed it) —
  fixed; 6.2's unimplemented tree-list derivation was untracked — added
  register item W20. README-vs-CLI flag sweep across 12 scripts: one
  genuine drift (README_understory described the retired
  --shrub-width-cell-frac width model) — fixed; other hits were
  cross-script references or explicit "replaced/does not exist" notes.
- 2026-11-10 — W5 georeferencing: anchored mini plot through run_pipeline
  (plot_center in a JSON tree list): scene geo block (EPSG 32610,
  zone from center), stem/canopy/shrub GeoTIFFs in EPSG:4326 with degree
  pixel sizes, DTM GeoTIFF compound EPSG:9707 with absolute heights, info
  JSONs geo bbox + TREE_CENTER_REAL + PLOT_CENTER, unanchored fixture/demo
  rasters stay CRS-less and skip the DTM GeoTIFF; run_all.py exit 0
  (260 PASS, suite section K; two bugs found en route: dtm_tif layout key
  landed in _TREE (KeyError in terrain), and load_anchor missed the
  pre-restructure scene location — stem/canopy maps run before
  restructure files the scene).

2026-11-11 — W5 review: restructure's plot-level instance masks were built from the
  anchored feature tif's degree transform (metre geometry vs degree grid -> wrong labels,
  no/double CRS). Fix: georef.local_grid_from_geo inverts the geo transform; masks compute
  in local metres, write EPSG:4326 with anchor; re-run smoke: labels 1-3 present, mask
  transform within 8e-10 deg of the feature raster.
2026-11-11 — W5 review: polar plot centers (lat outside UTM's -80..84) now raise a plain
  ValueError at anchoring (utm lib would die with its own OutOfRangeError past the ingest
  limits of agreement); -80/84 edges inclusive. Probe: conda run -n ssf georef edge
  battery (sydney anchor EPSG 32756/S, no-elev anchor, limit edges, scene round-trip).
2026-11-11 — W5 review: CSV tree list + plot_<UID>_report.json sidecar plot_center anchors
  end-to-end (geo block, PLOT_CENTER, BOUNDING_BOX all set; /tmp smoke run).
2026-11-11 — W5 review: suite section K asserts both label masks are EPSG:4326, transform
  within 1e-6 deg of the feature raster, and label all three trees; test suite exit 0.
2026-11-11 — W5 review: run_all.py exit 0, 266 PASS 0 FAIL; demo regen (seed 42) differs
  from examples/plot_demo only in the four generated_utc timestamps (byte-identical
  clouds/rasters/JSONs).

2026-11-11 — W6: stem map and CHM are 2-band per notes.md (stem band 2 = tree-point
  mask in the slab, uint16; CHM band 1 = max vegetation height (codes 1/2/3/8,
  grass 9 excluded as ground cover), band 2 = foliage mask, float32); smoke-run +
  suite section K asserts count/dtypes/band-2-implies-band-1; run_all exit 0.
2026-11-11 — W6: derived stages opt-in (--stem-map/--canopy-map/--normalize,
  default off). Core-only smoke: no map stages, no deep_learning dirs, scene
  without map links/blocks, CHM_PATH/STEM_PATH null, no normalized cloud.
2026-11-11 — W6: core run writes zero per-object clouds (generate/assemble flat
  staging deleted by restructure; terrain/understory/shrub_outputs per-object
  crops removed); build_info per-tree geometry = tree_id slices of the plot
  trimmed/raw clouds; extracted crops equal the slices (allclose 1e-9; float
  noise ~4e-15 from LAS offset arithmetic), suite sections core + L.
2026-11-11 — W6: extract_trees crops by tree_id/shrub_id from the resolved plot
  cloud, links into the scene (trees + new shrubs section); --surroundings
  window verified (crop gains neighbouring tree ids); shrub normalized clouds
  flow through normalize after extraction (demo: 7 normalized clouds).
2026-11-11 — W6: demo regenerated with the full derived set (--stem-map
  --canopy-map --normalize --extract-trees); second regen byte-identical
  except the four generated_utc timestamps; run_all.py exit 0.

2026-11-11 — W6 review: extraction battery — core-only extract resolves terrain
  (chain order), re-extract idempotent (byte-identical), missing plot cloud raises
  FileNotFoundError, --surroundings crops carry background tree ids; committed demo
  scene link audit: every link resolves (7 plot / 28 tree / 2 shrub).
2026-11-11 — W6 review: build_info slice values recompute independently from the
  plot cloud (tree 001 bbox exact, VOL_FOLIAGE 2.044 == 2.044); placement clouds
  carry only codes 1/2/3 so the CHM vegetation filter is inert there (probed).
2026-11-11 — W6 review: fixed terrain's "N tree DTM crops" counter (counted trees
  with canopy bboxes even when no DTM was written); widened the core-only
  no-per-object-clouds check to every individual_*/**/*.la[sz]; spec's "extraction
  is the only writer" claim corrected (normalize writes per-object _normalized
  variants of extracted crops); run_all exit 0.

2026-11-11 — Review round (W21): normalize.py retired with --normalize and every
  normalized path key; check.py parses all 29 modules, run_all.py exit 0 with no
  normalized artifacts in fixtures.
2026-11-11 — Review round (W22): fork-order split rule (dominant daughter by
  taper radius, ties by stem length, keeps parent order; branches parent + 1)
  in both element graphs and per-point branch_code; demo hardwoods now show
  orders 0..3; run_all.py exit 0.
2026-11-11 — Review round (W23): shrub zero-point diagnosis confirmed by
  synthetic repro (37/225 bounding-square corner shrubs lost every point to the
  circular-plot disc clip while records persisted); after footprint-constrained
  cell placement the same repro yields 0 zero-point shrubs.
2026-11-11 — Review round (W24/25): demo contracts verified by script — realised
  dbh_m present in generation JSONs, no dbh_m / voxel key in shrub info, no
  per-shrub volume JSON, no convex_hull in tree info, VOL_SHRUB == sum of
  per-shrub info mesh volumes, no normalized artifacts (demo regen, examples,
  exit 0).
2026-11-11 — Review round: ground-on-DTM invariant bound now derived from the
  DTM's own max slope (scale*slope + scale = 4.6 mm for the fixture) instead of
  the fixture-specific 2.5 mm; the shrub-placement change shifted the cloud
  bbox (LAS offset grid) and tripped the old bound (full suite exit 0 after).
2026-11-11 — Review-round audit: the two claims not yet probed directly now hold —
  kept full-pipeline fixture contains 0 *_normalized* artifacts (find,
  suite --keep); demo regen in a fresh dir is byte-identical to the committed
  examples/plot_demo except the four generated_utc timestamps (diff -rq).
  The normalized-artifact check was reinstated as a standing invariant
  (stronger than the deleted core-only one: any *_normalized* anywhere in the
  core-only or full run fails); suite exit 0 with both new checks PASS.
2026-11-11 — Per-commit historical audit (doc-first round): diff review of all
  10 commits vs messages — faithful, no strays. Worktree state runs: check.py +
  placement suite pass at 2d7dfe8/f70da55/280fb6b; full run_all exit 0 at
  f9a45a3. Known gap: commits 2-4 cannot run the cross suite (fixture.py still
  passed normalize=True until f9a45a3 — TypeError). Demo commit deleted all
  7 *_normalized.laz + 2 shrub volume JSONs; 0 *_normalized* tracked at HEAD.
2026-11-11 — Full end-to-end repo pass (post review round): check.py (29
  modules) + run_all.py exit 0; git clean, no pyc/scratch/secrets tracked,
  largest tracked file 252 KB; retired formats (normalized, per-shrub volume
  labels, dbh_m/voxel keys, tree-info hull) have zero live readers; demo
  scene link audit 44/44 resolve (links are relative to the plot dir's
  parent); colorize_plot smoke on the demo understory cloud OK (26,988
  points); demo plot/tree/shrub info keys match spec 8.4 exactly (canopy
  axes only, no dbh_m/voxel, DTM_PATH optional present). Doc gaps found and
  fixed: --extract-source/--extract-surroundings were undocumented (W6-era);
  the W23 shrub footprint placement was undocumented in README_understory.
2026-11-11 — Promoted the review-round probes into a standing third suite
  (tests/test_review_round_regression.py, in run_all.py): shrub footprint/zero-
  point invariants (W23), synthetic fork-order battery incl. radius-first
  dominance, ties and subordinate cascades (W22), and the committed-demo
  contract (links, retired artifacts, item 9/10/7 schemas). 21 checks,
  ~10 s, exit 0; mutation-tested (inverted dominance -> 5 FAIL, disabled disc
  filter -> 3 FAIL, both reverted); run_all.py exit 0 with three suites.
2026-11-14 — W28: stem-map mask rules. stem_map.py band 2 now masks only
  branch-order-0 band points (branch_code == 1) of non-excluded trees; trees with
  any fork below the DBH band (< DBH_HT - STEM_SECTION) are excluded from every
  stem mask (band 2, plot instance label, per-tree masks) and listed under
  excluded_trees in the bbox JSON / scene block; skeleton-derived masks use
  order-0 polylines only (new helpers polyline_orders, fork_below_band; raw plot
  cloud now carries branch_code at assembly so the default raw source can apply
  the order-0 rule). Probes: review-round suite section D (fork_below_band
  boundary, polyline_orders fallback, disc order filter + synthetic 3-tree
  build_stem_map e2e, 20 checks) and invariant suite section M (band 2 recomputed
  from the raw cloud, exclusion + per-tree mask presence, 6 checks); check.py
  clean; run_all.py exit 0, 335 PASS 0 FAIL. Demo regenerated (seed 42): diff vs
  committed demo = raw.laz branch_code column, scene stem_map mask_rule keys,
  generated_utc timestamps; xyz and all stem rasters identical (demo forks are
  above the band, band points all order-0).
2026-11-14 — W29: CHM mask is a filled canopy footprint, generated from geometry
  like the stem map. canopy_map.py band 2, per-tree canopy masks and the plot
  instance label are the filled 2D convex hull of each tree's foliage points
  (new RasterGrid.rasterize_polygon, Delaunay point-in-polygon), unioned with
  the point cells so hull-boundary points are never lost; degenerate hulls
  contribute point cells only; instance-label overlap goes to the taller crown.
  Hull JSONs carry footprint_xy/footprint_degenerate, bbox entries mask_source,
  scene canopy_map carries mask_rule. Probes: review-round suite section E
  (rasterize_polygon/hull units + synthetic 3-tree build_canopy_map e2e incl.
  taller-wins overlap, 26 checks) and invariant suite section N (band 2
  recomputed as union of filled hulls + point cells from the canopy source
  cloud, per-tree masks == filled hull crops, label cells inside footprints;
  19 checks); K band-2 check split (stem stays point-subset, canopy binary +
  non-empty on the anchored export). check.py clean; run_all.py exit 0, 379 PASS
  0 FAIL. Demo regenerated (seed 42): canopy mask tifs + hull/bbox JSONs + scene
  + timestamps only; plot canopy band 2 grows 6444 -> 50502 cells (interior
  filled); clouds unchanged.
2026-11-14 — W30: vary_env.py, per-plot environment draws for batch runs (spec
  Section 6.5). One env sidecar per plot table, copied with the table and its
  *_report.json to an output dir (must be empty unless --force); run_pipeline's
  _load_env picks them up unchanged. Terrain/ground keys reuse replicate.py's
  ranges/draw_env; shrub_cover+grass_cover are a joint draw with
  T ~ U[min(BA/A,0.5), max(1-BA/A,0.5)] (BA from table DBH, A from table/report
  geometry, CLI fallback) split uniformly, covers summing to T at 4 dp;
  per-plot seeds = sha256(run seed + plot UID). Probes: review-round suite
  section F (bounds/sum/clamp over BA/A in {0,.01,.3,.5,.7}, seed
  determinism, ENV_KEYS subset, two-plot e2e incl. _load_env pickup,
  manifest BA/A, report-geometry resolution, seed reproducibility,
  non-empty out-dir refusal; 20 checks) + CLI smoke on a 2-plot dir.
  check.py 30 modules clean; run_all.py exit 0, 400 PASS 0 FAIL.
2026-11-14 — Second review pass (W28/W29/W30): demo regenerated in a fresh dir is
  byte-identical to committed examples/plot_demo except the 4 generated_utc
  timestamps; commit stats match their messages (24/28/1/6/1/2 files); largest
  tracked file 256 KB. Fixed: stale "single-band" raster lines in stem_map.py /
  canopy_map.py docstrings and README_canopy_map.md (both rasters are 2-band
  since W6), and the W6 register row's "band 2 is the foliage mask" parenthetical
  now points at the W28/W29 mask contracts. check.py 30 modules clean;
  run_all.py exit 0, 400 PASS 0 FAIL.
- 2026-11-14 — vary_env/replicate error messages now say what failed:
  discover_tables reports nonexistent inputs with cwd + expected pattern,
  vary() reports out-dir-as-file / non-empty (with --force hint) /
  uncreatable out-dir, and main catches OSError; 5 new probes in
  test_review_round_regression.py section F — run_all.py exit 0,
  404 PASS 0 FAIL.
- 2026-11-14 — vary_env CLI + batch resilience: inputs now positional and/or
  -i/--input (repeatable), output -o/--out-dir; a failing table (e.g. empty
  plot_*.csv, previously an uncaught pandas EmptyDataError that cancelled the
  loop) is skipped and recorded in manifest "errors" with exit 1 at the end;
  is_tree_list_csv returns False on empty files. Probes in regression
  section F + live CLI run (2 good plots written, plot_bad skipped) —
  run_all.py: only the known W31 dictionary FAIL remains.
- 2026-11-27 — W32/W33 (owner rulings): per-tree/per-shrub deep_learning/
  folders removed (plot-level plot_placement/deep_learning/ stays); only the
  last processed plot cloud is kept (understory > terrain > trimmed > raw) via
  new final stage retain_cloud.py, which also prunes the scene JSON cloud links
  and re-points stem/canopy map source_cloud. Verified: check.py clean;
  run_all.py exit 0, 410 PASS 0 FAIL (cross-artifact suite run with the W31
  dictionary temporarily restored to 3b078eb to bypass the known pre-existing
  Hb KeyError on the shipped dictionary; restored afterwards — on the shipped
  dictionary the suite still stops at Hb exactly as on base 0209a3d);
  examples/plot_demo regenerated with the documented command (retains only
  understory.laz, no per-object deep_learning, no dangling scene links);
  retain_cloud.py re-run on the demo is a no-op; stem_map.py/canopy_map.py
  re-run on a cleaned fixture resolve the understory cloud and record the
  correct source_cloud.
- 2026-11-27 — W31 closed (owner decision "restore + fill defaults"): the
  six bounds/SPLIT_NUM keys dropped by the 2026-11-14 editor save are
  restored in data/functional_groups.json (W18-era 3b078eb values per entry,
  current values kept for all other keys); fia_helper.ensure_param_schema
  (new, called by load_func_group_db + param_editor load/save) fills
  documented-default keys with null + stderr warning, hard-errors on any
  other missing Section 8.6 key, and save always writes the full key set.
  sst_generator.legacy_row_params guards NaN SPLIT_NUM. Hb probe now passes
  on the shipped dictionary (DF-specific checks re-pointed at HW, the
  shipped 3-entry file); new W31 section G in the review suite (10 probes).
  check.py clean; run_all.py exit 0, 420 PASS 0 FAIL on the shipped
  dictionary, no temp patching.
- 2026-11-27 — W26 closed: new skeleton_viewer.py (standalone Tkinter +
  matplotlib 3D viewer for skeleton JSONs, raw/trimmed, dir paging; toggles
  radius-cylinders/branch-IDs/branch-angles/order-colors; wheel zoom, reset
  view, render to <skeleton>_view.png/.jpeg; headless core + --render CLI).
  Verified: check.py clean; new section H in the review suite (16 probes:
  segment counts vs polylines+branches, stem orders vs polyline_orders,
  branch angles in (0,180), taper radius, synthetic 90-deg branch angle,
  Poly3DCollection vs Line3DCollection modes, legend, png/jpg signatures,
  render-path default, .bmp refused, non-skeleton refused); run_all.py
  exit 0, 437 PASS 0 FAIL; CLI --render produced a 154 KB png on the demo.
- 2026-11-27 — doc-vs-code audit (post W26/W31/W32/W33): machine-checked spec
  8.2 layout vs layout.py keys, 8.3 dim table vs schema.PLOT_DIMS, 8.4 info
  attrs vs build_info.py — all consistent. Fixed stale docs: schema.py
  docstring (PLOT==TREE dims now, branch_id on both), stem_map.py docstring
  (per-tree crop/mask), README_restructure/canopy_map/stem_map per-tree
  sections, CHECKLIST shrub-output + map items + "build_info last", README
  build_info/run_pipeline "last stage" and extraction order, README
  scene_editor cloud selector/readiness, README_understory per-tree crops,
  spec Section 5 extraction bullet (normalize retired), README_skeleton_
  viewer headless flags. CLI-flag sweep vs argparse found no real stale
  flags (remaining --radius/--source/etc. hits are cross-references to other
  tools' flags). check.py clean; run_all.py exit 0, 437 PASS 0 FAIL.
- 2026-11-27 — skeleton_viewer.py GUI launch fix: run_gui imported Figure
  from the top-level matplotlib package (ImportError; Figure lives in
  matplotlib.figure, as scene_editor/param_editor already do). Fixed; GUI
  smoke-launched on this box (DISPLAY=:0) in file and directory mode — both
  ran clean until killed by timeout, no traceback; headless --render still
  fine. New suite probe pins the import path. check.py clean; run_all.py
  exit 0, 438 PASS 0 FAIL.
- 2026-11-27 — W34 degenerate-branch fix verified: treesim.py now clamps
  h2 = max(h2, h1) and skips branches with rout <= 0. Unit probes (forced
  h2<h1 ranges, 5 seeds) pass; demo regenerated via run_pipeline.py
  (--radius 15 --seed 42 --points-per-metre 256 --generate-dtm --understory
  --stem-map --canopy-map --extract-trees, exit 0): plot_demo_004 now has
  h2 = h1 = 7.42, 92 branches, min radius 0.083 m, min length 0.414 m, no
  zero-radius branches in any demo tree. run_all.py exit 0, 450 PASS 0 FAIL;
  check.py clean.
- 2026-11-27 — W20 param-editor tree-list derivation verified: content sniff
  (tree-list CSV/JSON vs dictionary JSON/legacy CSV), derive_dictionary
  (per-code entries, observed DBH/HT min/max bounds, shape keys inherited
  from the resolved group per Section 8.1 order, provenance DESCRIPTION,
  full 8.6 key set via W31 fill), JSON list form, load_source routing.
  14 new probes in review-suite section J; run_all.py exit 0, 464 PASS
  0 FAIL; check.py clean.
- 2026-11-27 — W20 review fixes verified (independent child review of 5ef3a1d
  found 4 defects): JSON sniff now requires a non-empty "trees" list (a
  dictionary group named "trees" no longer misroutes; derived dicts with a
  "trees" entry save and reopen), resolve_tree_code catches OverflowError
  (TREE_CODE "inf"), TREE_CODE read as string at CSV load + integral-float
  collapse (entry "108" not "108.0"), validate_plot rejects non-finite
  DBH/HT. 6 new probes in section J (20 total). run_all.py exit 0,
  470 PASS 0 FAIL; demo regen byte-identical except generated_utc/LAS
  timestamps (reverted); check.py clean.
- 2026-11-27 — param editor Generate-button bug (reported by owner) fixed:
  _read_table numerified the label column, so a numeric-looking FUNC_GROUP
  ('312') became 312.0 and raised TypeError on the str-dtype column inside
  _generate (outside its try) — button appeared dead on W20-derived
  dictionaries. Fix: coerce_cell keeps column 0 a string; _generate reads
  the table inside the try so readback errors show in the dialog; duplicate
  FUNC_GROUP now raises a clear ValueError at load (was ambiguous-Series
  crash on legacy per-tree CSVs). GUI repro: select '312' column, Generate
  -> OK; run_all.py exit 0, 473 PASS 0 FAIL; check.py clean.
- 2026-11-27 — W35 parquet dataset mode + workers verified: pyarrow 26
  installed in ssf (owner-approved). Mini pipeline runs in both modes exit 0;
  parquet vs json retained clouds bit-identical (max diff 0.0, all extra dims
  equal), trimmed element counts match; serial == --workers 2 (clouds diff
  0.0, elements equal); .pipeline_done resume skips done plots; skeleton
  round-trips through elements.parquet match the json demo (93 elements /
  92 branches, geometry exact); skeleton_viewer pages parquet plots via
  dataset:// paths and --export-json re-materializes 18 sidecars. 18 new
  probes in section K; run_all.py exit 0, 491 PASS 0 FAIL; check.py clean.
  Demo regenerated with --store json: only diff was scene "store" field +
  timestamps (reverted; demo stays json-pinned).
- 2026-12-14 — 2026-12-14 codebase-review fixes (read-only review, see
  ~/agent-memory/projects/plausibilitree-review-2026-12-14.md): (a)
  sst_generator.resolve_tree_code/_spcd_mapped catch OverflowError like the
  W20 param_editor fix — TREE_CODE 'inf'/'1e999' no longer crashes the whole
  generate_trees batch via entry_for; (b) restructure._tree_uids and
  terrain._write_tree_terrain take tree uids from dataset_store.tree_id_map
  in parquet mode — fresh parquet run now logs "restructured N trees" (was 0),
  deletes the staged per-tree clouds, and writes one DTM crop per tree (was 0);
  (c) atomic writes: layout.write_json_atomic/write_text_atomic (temp +
  os.replace) used by all scene writers, param_editor.save_table, and
  dataset_store.write_table/mark_done; las.py writes clouds via temp +
  os.replace keeping the .laz suffix; build_info._scene raises on a corrupt
  scene instead of returning {}; (d) tree_list.validate_plot finite-checks
  X/Y/Z and wraps float() failures in a friendly ValueError. Probes added to
  review-suite sections J/K (OverflowError x4, parquet scene/staged/DTM x5,
  atomic/corrupt x3, X/Y/Z x4). check.py clean; run_all.py exit 0, 508 PASS
  0 FAIL.
- 2026-12-14 — docs pass over the 2026-12-14 review findings (doc-first:
  Plausibilitree.md edited first): spec §11 register semantic-code bullet now
  0/1/2/3/8/9 (W14), §8.2 trees.parquet lists raw_header_json/trimmed_header_json,
  §9 drops retired MAX_DENSITY and the stale "until W16" phrasing, §8.1 moves Z
  to optional (carried through to output; placement is 2D). README_run_pipeline:
  --radius default 7.315, terrain always runs (flat plane without DTM flags),
  understory runs without a DTM, --stop-on-error ends only that plot's chain
  (exit 3 on any failure, no exit 2), hand-run sequence carries --store.
  README.md: real per-object dir names, dataset/ dir, 6-required+optional-Z
  contract, companion project is ../plausibilitree-DL, stage-reference --help
  caveat for colorize_plot. README_terrain: semantic 0 (ground), --source
  default trimmed, terrain-always-runs. README_assembly: trimmed-flag clause
  removed (W14/W15). README_skeleton_viewer: dataset:// pseudo-paths incl.
  with --render (help text fixed in skeleton_viewer.py). examples/README link
  fixed. terrain.py semantic_note now says 0 ground and the demo scene was
  regenerated (only the note + "store": "json" changed; timestamp/LAS churn
  reverted). All md links resolve (scripted check); check.py clean; run_all.py
  exit 0, 508 PASS 0 FAIL.
- 2026-12-14 — dead-code cleanup from the 2026-12-14 review: (1) removed
  las.read_points_las (never called) and dropped it plus the also-unused
  export_points_las from the import lines of assemble_plot/canopy_map/
  restructure/stem_map/terrain/understory (export_points_las stays —
  generate_example_tree.py uses it); (2) wired dataset_store.set_tree_cloud/
  set_shrub_cloud from extract_trees in parquet mode, so tree_las_rel /
  shrub_las_rel are populated with the collection-root-relative cloud path
  (spec §8.2) — verified against the json-mode scene links; (3) deleted
  unreferenced helpers tree_list.save_plot, layout.tree_keys/plot_keys,
  fia_helper.plot_bbox (+ its README_fia_helper API-list entry),
  stem_map._tree_uid (+ now-unused tree_list import), and the unused _Fig
  import in the review suite. 3 new section-K probes. check.py clean;
  run_all.py exit 0, 511 PASS 0 FAIL.
- 2026-12-14 — remaining 2026-12-14 review items: (1) treesim global-RNG
  bridge scoped via new treesim.seeded_stream(seed) context (lock + save/
  restore of numpy global state) used by sst_generator.build and the
  param_editor preview — generate_trees output verified byte-identical to
  pre-change baseline (diff -r, excl. generation.json), and build() leaves
  the global RNG state untouched; the import-time trimesh patch stays
  (tests rely on it). (2) all 13 CLI mains now exit 1 with
  "module.py: ErrorType: msg" instead of a traceback on bad input
  (OSError/ValueError/KeyError); colorize_plot.py also handles -h/--help.
  (3) --rotation-step validated with ValueError (was assert; 0 gave
  ZeroDivisionError). (4) dead RNG fallbacks now raise: vegetation shrub
  mesh and assemble_plot.resolve_collisions require a seeded rng; fia_helper
  --seed defaults to 42 (recorded in the report; two seedless runs now
  byte-identical). (5) run_pipeline takes a per-plotdir flock
  (.pipeline.lock) so concurrent runs refuse instead of racing the parquet
  tables. (6) .gitignore covers example001.las/.ply and .pipeline.lock;
  README notes same-seed regen differs only in wall-clock metadata. 9 new
  probes in section J. check.py clean; run_all.py exit 0, 520 PASS 0 FAIL.
- 2026-12-14 — verification pass on the remaining-items batch (0405e37..
  13ea3cf): full-pipeline A/B via git worktree at 7338bda vs HEAD — demo
  regen (seed 42, all stages, --store json) byte-identical except
  *_generation.json timestamps (diff -r rc=0), so the seeded_stream RNG
  scoping is output-neutral end to end. 5 gap probes added to section J:
  editor preview deterministic + global-RNG-untouched, same-seed build
  deterministic, assemble_plot missing-csv clean error, fia_helper seedless
  double-run byte-identical (default 42 recorded), example001.las
  gitignored. run_all.py exit 0, 525 PASS 0 FAIL; check.py clean.
- 2026-12-17 — W8 HELIOS++ scan stage (voxel path): HELIOS v2.2.2 probed in the
  `helios` conda env — asset refs are `file#id` (scanners_tls.xml#panoscanner /
  platforms.xml#tripod), scene params need `type` attrs with voxelSize inside
  xyzloader, xyz paths resolve from HELIOS's CWD, static leg needs
  headRotateStart/Stop (0/360) for duration, vertical angles are from +z
  (lower hemisphere 90..270), and multithreaded pulse computation is NOT
  deterministic — `-j 1` + `--seed` is bit-exact (verified). Implemented
  helios_scan.py (opt-in `--helios` in run_pipeline, last after retain_cloud;
  outputs plot_placement/helios/ + scene `helios` block; export-only mode
  without a binary) + layout keys + spec §5/§8.2/§8.5/§9/§11 + README_helios.md.
  Probes: review-suite section L (XML shape, xyz rows, export-only, dry-run
  wiring, live mini sim 4,000->70,453 pts deterministic); full pipeline with
  --helios on plot_demo.csv (seed 42, 64 pts/m, understory): 18,216 retained
  cloud -> 57,313 acquired pts in plot_demo_helios.laz, scene block
  simulated=true version 2.2.2. check.py clean (34 modules); run_all.py exit 0,
  535 PASS 0 FAIL.
