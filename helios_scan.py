"""
helios_scan.py: HELIOS++ scan simulation — opt-in derived stage, run last
(after retain_cloud) when requested with --helios (spec item W8,
voxelized-cloud path; the objloader polygon-mesh pathway is item W9).

HELIOS++ v2.2.2 has no LAS loader, so the input cloud is exported to ASCII
xyz and voxelized by HELIOS's xyzloader filter (`voxelSize`). The plot is
scanned once from a static tripod position at the plot centre: the survey
references the scanner and platform by asset id (defaults
`scanners_tls.xml#panoscanner` / `platforms.xml#tripod` from HELIOS's
shipped assets) and the single leg carries platformSettings (x, y, z =
--scanner-height, movePerSec_m=0) plus scannerSettings overrides (scan
angle, vertical range, resolutions, pulse/scan frequency, beam divergence,
head-rotation range). The source cloud resolves like the map stages
(--source falls back along understory > terrain > trimmed > raw, item
W33), so the stage works on a retained plot.

Reproducibility (spec principle 6): --seed is passed to HELIOS and the
simulation is pinned to a single worker (-j 1) — in v2.2.2 the
multi-threaded pulse computation is not deterministic, while -j 1 with a
fixed seed is bit-exact.

Outputs (spec Section 8.2, plot_placement/helios/ — plot-level files in
both store modes, no parquet columns): <plot>_survey.xml, scene/<plot>.xml
+ scene/<plot>.xyz, the raw acquisition cloud <plot>_helios.laz (HELIOS's
own point format, NOT the canonical Section 8.3 schema), the HELIOS run
directory <plot>_helios_run/ and the captured log <plot>_helios_log.txt.
The scene JSON gains a `helios` block (source cloud/stage, voxel size,
scanner/platform ids, leg parameters, seed, HELIOS version, simulated
flag, output link, point count, command).

When no HELIOS binary is found (--helios-bin / PATH / the `helios` conda
env), the stage runs in export-only mode: it writes the survey/scene/xyz
and records the exact command with "simulated": false, and exits 0.

    python helios_scan.py plot_11519.csv
"""

from __future__ import annotations

import argparse
import glob
import json
import os
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET

import las
import layout

DEFAULT_SCANNER = "scanners_tls.xml#panoscanner"
DEFAULT_PLATFORM = "platforms.xml#tripod"
DEFAULT_VOXEL_SIZE = 0.1        # HELIOS_VOXEL, m
DEFAULT_SCANNER_HEIGHT = 1.7    # HELIOS_SCANNER_HEIGHT, m
DEFAULT_MATNAME = "conifer"     # HELIOS spectral-library material


# ---------------------------------------------------------------------------
# HELIOS binary / assets / version resolution
# ---------------------------------------------------------------------------

def find_helios_bin(explicit=None):
    """Locate the HELIOS++ binary: `explicit` first, then PATH, then the
    `helios` conda env (via `conda info --base`). Returns (bin_path, cmd)
    where cmd is the argv prefix used to invoke it (conda-run-wrapped when
    the binary lives in a conda env, so its shared libs resolve), or
    (None, None) when no binary is found."""
    if explicit:
        if not (os.path.isfile(explicit) and os.access(explicit, os.X_OK)):
            raise ValueError(f"--helios-bin {explicit} is not an executable file")
        return explicit, [explicit]
    found = shutil.which("helios")
    if found:
        return found, [found]
    conda = shutil.which("conda")
    if conda:
        try:
            base = subprocess.run([conda, "info", "--base"],
                                  capture_output=True, text=True,
                                  timeout=30).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            base = ""
        if base:
            cand = os.path.join(base, "envs", "helios", "bin", "helios")
            if os.path.isfile(cand) and os.access(cand, os.X_OK):
                # invoke through conda run so the env's libraries resolve
                return cand, [conda, "run", "-n", "helios", "helios"]
    return None, None


def helios_assets_dir(explicit=None, bin_path=None):
    """HELIOS assets/data directory (scanner/platform XMLs, spectra): explicit
    --helios-assets first, else the pyhelios package's data dir inside the
    conda env that owns `bin_path`, else None (HELIOS's own default)."""
    if explicit:
        if not os.path.isdir(explicit):
            raise ValueError(f"--helios-assets {explicit} is not a directory")
        return explicit
    if bin_path:
        m = re.match(r"^(.*/envs/[^/]+)/bin/helios$", bin_path)
        if m:
            hits = sorted(glob.glob(os.path.join(
                m.group(1), "lib", "python*", "site-packages",
                "pyhelios", "data")))
            if hits and os.path.isdir(hits[0]):
                return hits[0]
    return None


def helios_version(cmd):
    """HELIOS version string from `<cmd> --version`, or None on failure."""
    try:
        out = subprocess.run([*cmd, "--version"], capture_output=True,
                             text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    m = re.search(r"[Hh][Ee][Ll][Ii][Oo][Ss]\+?\s*(?:VERSION\s*)?v?(\d+\.\d+\.\d+)",
                  (out.stdout or "") + (out.stderr or ""))
    return m.group(1) if m else None


# ---------------------------------------------------------------------------
# XML writers (HELIOS v2.2.2 shapes, verified against the shipped XSDs)
# ---------------------------------------------------------------------------

def write_scene_xml(path, xyz_rel, voxel_size, matname=DEFAULT_MATNAME):
    """Scene XML: one part, xyzloader voxelizing the ASCII cloud at
    `voxel_size` (paths are resolved by HELIOS relative to its CWD, so
    `xyz_rel` must be CWD-relative)."""
    doc = ET.Element("document")
    scene = ET.SubElement(doc, "scene", id="plot", name="plot")
    part = ET.SubElement(scene, "part")
    filt = ET.SubElement(part, "filter", type="xyzloader")
    ET.SubElement(filt, "param", type="string", key="filepath", value=xyz_rel)
    ET.SubElement(filt, "param", type="string", key="separator", value=" ")
    ET.SubElement(filt, "param", type="double", key="voxelSize",
                  value=str(float(voxel_size)))
    ET.SubElement(filt, "param", type="int", key="estimateNormals", value="1")
    ET.SubElement(filt, "param", type="vec3", key="defaultNormal",
                  value="0;0;1")
    if matname:
        ET.SubElement(filt, "param", type="string", key="matname", value=matname)
    ET.indent(doc)
    layout.write_text_atomic(path, '<?xml version="1.0" encoding="UTF-8"?>\n'
                           + ET.tostring(doc, encoding="unicode") + "\n")


def write_survey_xml(path, *, name, platform, scanner, scene_ref, seed,
                     scan_x, scan_y, scan_z,
                     scan_angle_deg, vertical_min_deg, vertical_max_deg,
                     horizontal_resolution_deg, vertical_resolution_deg,
                     pulse_freq_hz, scan_freq_hz, beam_divergence_rad,
                     head_rotate_start_deg, head_rotate_stop_deg):
    """Survey XML: one static leg. Scanner/platform are asset references
    (`file#id`); vertical angles are measured from +z (up) in v2.2.2, so the
    lower hemisphere is 90..270 deg."""
    doc = ET.Element("document")
    survey = ET.SubElement(doc, "survey", name=name, platform=platform,
                           scanner=scanner, scene=scene_ref,
                           seed=str(int(seed)))
    leg = ET.SubElement(survey, "leg")
    ET.SubElement(leg, "platformSettings",
                  x=f"{scan_x:.6f}", y=f"{scan_y:.6f}", z=f"{scan_z:.6f}",
                  movePerSec_m="0")
    ET.SubElement(leg, "scannerSettings",
                  active="true",
                  scanAngle_deg=str(float(scan_angle_deg)),
                  pulseFreq_hz=str(float(pulse_freq_hz)),
                  scanFreq_hz=str(float(scan_freq_hz)),
                  verticalAngleMin_deg=str(float(vertical_min_deg)),
                  verticalAngleMax_deg=str(float(vertical_max_deg)),
                  headRotateStart_deg=str(float(head_rotate_start_deg)),
                  headRotateStop_deg=str(float(head_rotate_stop_deg)),
                  horizontalResolution_deg=str(float(horizontal_resolution_deg)),
                  verticalResolution_deg=str(float(vertical_resolution_deg)),
                  beamDivergence_rad=str(float(beam_divergence_rad)))
    ET.indent(doc)
    layout.write_text_atomic(path, '<?xml version="1.0"?>\n'
                           + ET.tostring(doc, encoding="unicode") + "\n")


def export_xyz(path, xyz):
    """ASCII xyz (space-separated, 6 decimals — the canonical clouds use a
    0.001 m LAS scale), one point per line, for HELIOS's xyzloader."""
    import numpy as np
    xyz = np.asarray(xyz, dtype=np.float64)
    layout.write_text_atomic(
        path, "\n".join(f"{x:.6f} {y:.6f} {z:.6f}"
                        for x, y, z in xyz[:, :3]) + "\n")


# ---------------------------------------------------------------------------
# the stage
# ---------------------------------------------------------------------------

def run_helios_scan(plot_dir, plot_uid, *,
                    source=None, voxel_size=DEFAULT_VOXEL_SIZE,
                    scanner=DEFAULT_SCANNER, platform=DEFAULT_PLATFORM,
                    matname=DEFAULT_MATNAME,
                    scan_x=None, scan_y=None, scanner_height=DEFAULT_SCANNER_HEIGHT,
                    scan_angle_deg=180.0, vertical_min_deg=90.0,
                    vertical_max_deg=270.0,
                    horizontal_resolution_deg=0.1, vertical_resolution_deg=0.1,
                    pulse_freq_hz=300000.0, scan_freq_hz=60.0,
                    beam_divergence_rad=0.0003,
                    head_rotate_start_deg=0.0, head_rotate_stop_deg=360.0,
                    seed=42, helios_bin=None, helios_assets=None,
                    export_only=False, timeout=3600, verbose=True):
    """Run the HELIOS++ stage on one plot. Returns the scene-block dict."""
    stage, cloud = layout.resolve_cloud_stage(plot_dir, plot_uid,
                                              prefer=source)
    if cloud is None:
        raise FileNotFoundError(
            f"{plot_uid}: no plot cloud in {layout.plot_las_dir(plot_dir)} "
            f"(stages {layout.CLOUD_STAGES})")
    xyz, _extra = las.read_canonical_las(cloud)

    hdir = layout.helios_dir(plot_dir)
    os.makedirs(os.path.join(hdir, "scene"), exist_ok=True)
    survey_path = layout.plot_path(plot_dir, plot_uid, "helios_survey")
    scene_xml = layout.plot_path(plot_dir, plot_uid, "helios_scene")
    xyz_path = layout.plot_path(plot_dir, plot_uid, "helios_xyz")
    log_path = layout.plot_path(plot_dir, plot_uid, "helios_log")
    run_dir = layout.plot_path(plot_dir, plot_uid, "helios_run_dir",
                               create=False)
    out_laz = layout.plot_path(plot_dir, plot_uid, "helios_las", create=False)

    # scan position: explicit --scan-x/--scan-y, else the cloud's XY centre
    if scan_x is None or scan_y is None:
        cx = float((xyz[:, 0].min() + xyz[:, 0].max()) / 2)
        cy = float((xyz[:, 1].min() + xyz[:, 1].max()) / 2)
        scan_x = cx if scan_x is None else scan_x
        scan_y = cy if scan_y is None else scan_y

    export_xyz(xyz_path, xyz)
    write_scene_xml(scene_xml, os.path.relpath(xyz_path, hdir).replace(os.sep, "/"),
                    voxel_size, matname)
    write_survey_xml(survey_path, name=plot_uid, platform=platform,
                     scanner=scanner,
                     scene_ref=os.path.relpath(scene_xml, hdir).replace(os.sep, "/")
                               + "#plot",
                     seed=seed, scan_x=scan_x, scan_y=scan_y,
                     scan_z=float(scanner_height),
                     scan_angle_deg=scan_angle_deg,
                     vertical_min_deg=vertical_min_deg,
                     vertical_max_deg=vertical_max_deg,
                     horizontal_resolution_deg=horizontal_resolution_deg,
                     vertical_resolution_deg=vertical_resolution_deg,
                     pulse_freq_hz=pulse_freq_hz, scan_freq_hz=scan_freq_hz,
                     beam_divergence_rad=beam_divergence_rad,
                     head_rotate_start_deg=head_rotate_start_deg,
                     head_rotate_stop_deg=head_rotate_stop_deg)

    root = os.path.dirname(os.path.abspath(plot_dir))
    src_rel = os.path.relpath(cloud, root).replace(os.sep, "/")
    block = {
        "source_cloud": src_rel,
        "source_stage": stage,
        "voxel_size_m": float(voxel_size),
        "matname": matname,
        "scanner": scanner,
        "platform": platform,
        "scan_position_m": [float(scan_x), float(scan_y),
                            float(scanner_height)],
        "leg": {
            "scan_angle_deg": float(scan_angle_deg),
            "vertical_angle_min_deg": float(vertical_min_deg),
            "vertical_angle_max_deg": float(vertical_max_deg),
            "horizontal_resolution_deg": float(horizontal_resolution_deg),
            "vertical_resolution_deg": float(vertical_resolution_deg),
            "pulse_freq_hz": float(pulse_freq_hz),
            "scan_freq_hz": float(scan_freq_hz),
            "beam_divergence_rad": float(beam_divergence_rad),
            "head_rotate_start_deg": float(head_rotate_start_deg),
            "head_rotate_stop_deg": float(head_rotate_stop_deg),
        },
        "seed": int(seed),
        "survey": layout.plot_rel(plot_dir, plot_uid, "helios_survey"),
        "scene_xml": layout.plot_rel(plot_dir, plot_uid, "helios_scene"),
        "input_xyz": layout.plot_rel(plot_dir, plot_uid, "helios_xyz"),
        "n_input_points": int(len(xyz)),
    }

    bin_path, cmd = find_helios_bin(helios_bin)
    assets = helios_assets_dir(helios_assets, bin_path)
    version = helios_version(cmd) if cmd else None
    if version:
        block["helios_version"] = version

    if export_only or cmd is None:
        block["simulated"] = False
        block["helios_bin"] = bin_path
        command = ([*(cmd or ["helios"]), os.path.relpath(survey_path, hdir)]
                   + (["--assets", assets] if assets else [])
                   + ["--output", os.path.relpath(run_dir, hdir),
                      "--lasOutput", "--seed", str(int(seed)), "-j", "1"])
        block["command"] = command
        block["output_cloud"] = None
        block["point_count"] = 0
        layout.write_text_atomic(log_path,
                                 "export-only mode: HELIOS binary "
                                 + ("not found" if cmd is None else
                                    "disabled with --export-only")
                                 + "; survey/scene/xyz written, command:\n"
                                 + " ".join(command) + "\n")
        if verbose:
            print(f"{plot_uid}: HELIOS export-only ({len(xyz):,} input points, "
                  f"voxel {voxel_size} m, source {stage}); binary "
                  f"{'not found' if cmd is None else 'disabled'} — run: "
                  + " ".join(command))
    else:
        if os.path.isdir(run_dir):
            shutil.rmtree(run_dir)
        os.makedirs(run_dir)
        command = ([*cmd, os.path.relpath(survey_path, hdir)]
                   + (["--assets", assets] if assets else [])
                   + ["--output", os.path.relpath(run_dir, hdir),
                      "--lasOutput", "--seed", str(int(seed)), "-j", "1"])
        proc = subprocess.run(command, cwd=hdir, capture_output=True,
                              text=True, timeout=timeout)
        layout.write_text_atomic(
            log_path, (proc.stdout or "") + (proc.stderr or ""))
        if proc.returncode != 0:
            tail = ((proc.stderr or proc.stdout or "").strip().splitlines()
                    or ["no output"])
            raise RuntimeError(
                f"HELIOS++ failed (exit {proc.returncode}): {tail[-1]} "
                f"(full log: {os.path.relpath(log_path, root)})")
        hits = sorted(glob.glob(os.path.join(
            run_dir, plot_uid, "*", "leg*_points.las")))
        if not hits:
            raise RuntimeError(
                f"HELIOS++ produced no leg*_points.las under "
                f"{os.path.relpath(run_dir, root)} (exit 0; see log)")
        import laspy
        acq = laspy.read(hits[0])
        las._write_atomic(acq, out_laz)     # .laz suffix -> lazrs compression
        block["simulated"] = True
        block["helios_bin"] = bin_path
        block["command"] = command
        block["output_cloud"] = layout.plot_rel(plot_dir, plot_uid, "helios_las")
        block["point_count"] = int(len(acq.points))
        if verbose:
            print(f"{plot_uid}: HELIOS++ v{version} scan of {stage} cloud "
                  f"({len(xyz):,} pts, voxel {voxel_size} m) from "
                  f"({scan_x:.2f}, {scan_y:.2f}, {scanner_height} m) -> "
                  f"{len(acq.points):,} acquired points "
                  f"({os.path.basename(out_laz)}, seed {seed})")

    # scene JSON link block
    scene_path = layout.plot_path(plot_dir, plot_uid, "scene", create=False)
    if os.path.exists(scene_path):
        with open(scene_path) as f:
            scene = json.load(f)
        scene["helios"] = block
        layout.write_json_atomic(scene_path, scene)
    else:
        block["_note"] = "scene JSON not found; helios metadata orphaned"
    return block


def main():
    ap = argparse.ArgumentParser(
        description="HELIOS++ scan simulation on a plot cloud (spec item W8; "
                    "opt-in stage, run after retain_cloud). Export-only when "
                    "no HELIOS binary is found.")
    ap.add_argument("csv", nargs="+", help="plot table csv(s)")
    ap.add_argument("-d", "--plot-dir", default=None)
    ap.add_argument("--source", default="understory",
                    choices=["understory", "terrain", "trimmed", "raw"],
                    help="preferred plot cloud; falls back along understory > "
                         "terrain > trimmed > raw (W33)")
    ap.add_argument("--voxel-size", type=float, default=DEFAULT_VOXEL_SIZE,
                    help=f"HELIOS xyzloader voxel size, m (default {DEFAULT_VOXEL_SIZE})")
    ap.add_argument("--scanner", default=DEFAULT_SCANNER,
                    help=f"HELIOS scanner asset id (default {DEFAULT_SCANNER})")
    ap.add_argument("--platform", default=DEFAULT_PLATFORM,
                    help=f"HELIOS platform asset id (default {DEFAULT_PLATFORM})")
    ap.add_argument("--matname", default=DEFAULT_MATNAME,
                    help=f"HELIOS spectral-library material for the voxels "
                         f"(default {DEFAULT_MATNAME})")
    ap.add_argument("--scan-x", type=float, default=None,
                    help="scan position x, m (default: source cloud XY centre)")
    ap.add_argument("--scan-y", type=float, default=None,
                    help="scan position y, m (default: source cloud XY centre)")
    ap.add_argument("--scanner-height", type=float, default=DEFAULT_SCANNER_HEIGHT,
                    help=f"scan position z, m (default {DEFAULT_SCANNER_HEIGHT})")
    ap.add_argument("--scan-angle", type=float, default=180.0,
                    help="vertical FOV, deg (default 180)")
    ap.add_argument("--vertical-min", type=float, default=90.0,
                    help="vertical angle min, deg from +z (default 90 = horizon)")
    ap.add_argument("--vertical-max", type=float, default=270.0,
                    help="vertical angle max, deg from +z (default 270 = nadir)")
    ap.add_argument("--horizontal-resolution", type=float, default=0.1)
    ap.add_argument("--vertical-resolution", type=float, default=0.1)
    ap.add_argument("--pulse-freq", type=float, default=300000.0)
    ap.add_argument("--scan-freq", type=float, default=60.0)
    ap.add_argument("--beam-divergence", type=float, default=0.0003)
    ap.add_argument("--head-rotate-start", type=float, default=0.0)
    ap.add_argument("--head-rotate-stop", type=float, default=360.0)
    ap.add_argument("--seed", type=int, default=42,
                    help="seed passed to HELIOS (with -j 1 the run is "
                         "bit-deterministic)")
    ap.add_argument("--helios-bin", default=None,
                    help="path to the helios binary (default: PATH, then the "
                         "`helios` conda env)")
    ap.add_argument("--helios-assets", default=None,
                    help="HELIOS assets/data dir (default: the pyhelios "
                         "package data dir of the resolved env)")
    ap.add_argument("--export-only", action="store_true",
                    help="write survey/scene/xyz + command only, do not run "
                         "HELIOS even when a binary is found")
    ap.add_argument("--timeout", type=float, default=3600.0,
                    help="HELIOS subprocess timeout, s (default 3600)")
    args = ap.parse_args()

    for path in args.csv:
        plot_uid = os.path.splitext(os.path.basename(path))[0]
        plot_dir = args.plot_dir or os.path.join(
            os.path.dirname(os.path.abspath(path)), plot_uid)
        run_helios_scan(plot_dir, plot_uid,
                        source=args.source, voxel_size=args.voxel_size,
                        scanner=args.scanner, platform=args.platform,
                        matname=args.matname,
                        scan_x=args.scan_x, scan_y=args.scan_y,
                        scanner_height=args.scanner_height,
                        scan_angle_deg=args.scan_angle,
                        vertical_min_deg=args.vertical_min,
                        vertical_max_deg=args.vertical_max,
                        horizontal_resolution_deg=args.horizontal_resolution,
                        vertical_resolution_deg=args.vertical_resolution,
                        pulse_freq_hz=args.pulse_freq,
                        scan_freq_hz=args.scan_freq,
                        beam_divergence_rad=args.beam_divergence,
                        head_rotate_start_deg=args.head_rotate_start,
                        head_rotate_stop_deg=args.head_rotate_stop,
                        seed=args.seed, helios_bin=args.helios_bin,
                        helios_assets=args.helios_assets,
                        export_only=args.export_only, timeout=args.timeout)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, KeyError, RuntimeError) as e:
        raise SystemExit(f"{os.path.basename(__file__)}: {type(e).__name__}: {e}")
