# HELIOS++ scan simulation

Opt-in derived stage `helios_scan.py` (spec Section 5, item W8): re-simulate
the acquisition of a plot with a local [HELIOS++](https://github.com/3dgeo-heidelberg/helios)
install, producing a realistic scan of the synthetic scene. In
`run_pipeline.py` it runs last, after `retain_cloud.py`, on the retained
plot cloud:

```
python run_pipeline.py plots --seed 42 --understory --helios
# or by hand:
python helios_scan.py plot_11519.csv --source understory --seed 42
```

## Input path (voxelized cloud — HELIOS v2.2.2 has no LAS loader)

The source plot cloud (`--source understory`, resolved like the map stages
along understory > terrain > trimmed > raw, item W33) is exported to ASCII
xyz and voxelized by HELIOS's `xyzloader` filter at `--voxel-size`
(default 0.1 m, HELIOS_VOXEL). The plot is scanned once from a static
tripod position: `--scan-x/--scan-y` (default: the source cloud's XY
centre), `--scanner-height` (default 1.7 m, HELIOS_SCANNER_HEIGHT). The
scanner and platform are referenced by **asset id** from HELIOS's shipped
assets — `--scanner scanners_tls.xml#panoscanner` and
`--platform platforms.xml#tripod` by default; other ids in
`scanners_tls.xml` / `scanners_als.xml` / `platforms.xml` (riegl_vz400,
vlp16, livox_*, …) work the same way. The single survey leg carries
`platformSettings x y z movePerSec_m="0"` and `scannerSettings` overrides:
`--scan-angle` (vertical FOV, deg), `--vertical-min/--vertical-max`
(deg from +z, up; the lower hemisphere is 90..270), `--horizontal-resolution`
/ `--vertical-resolution` (deg), `--pulse-freq`, `--scan-freq`,
`--beam-divergence`, `--head-rotate-start/--head-rotate-stop` (horizontal
FOV, deg; 0..360 = full revolution), and `--matname`, the spectral-library
material assigned to the voxels (default `conifer`; spectra ship in the
assets dir).

## Reproducibility

`--seed` is passed to HELIOS and the simulation is pinned to a single worker
(`-j 1` is always added): in HELIOS v2.2.2 the multi-threaded pulse
computation is **not** deterministic, while `-j 1` with a fixed seed is
bit-exact. The seed and all leg parameters are recorded in the scene JSON.

## Outputs (plot_placement/helios/, plot-level files in both store modes)

```
plot_11519/
  plot_placement/
    helios/
      plot_11519_survey.xml          the survey (one static leg)
      scene/plot_11519.xml           scene XML (xyzloader + voxelSize)
      scene/plot_11519.xyz           the exported input cloud (ASCII xyz)
      plot_11519_helios.laz          raw acquisition cloud — HELIOS's own
                                     point format, NOT the canonical
                                     Section 8.3 extra-dim schema
      plot_11519_helios_run/         HELIOS output dir (leg*_points.las, …)
      plot_11519_helios_log.txt      captured HELIOS stdout/stderr
    textual/plot_11519_scene.json    gains a "helios" block: source cloud
                                     + stage, voxel size, scanner/platform
                                     ids, leg parameters, seed, HELIOS
                                     version, simulated flag, output link,
                                     point count, exact command
```

## Binary resolution and export-only mode

The binary is resolved in order: `--helios-bin` > `helios` on PATH > the
`helios` conda env (`conda run -n helios helios …`). The assets dir is
`--helios-assets` or the `pyhelios` package's `data/` inside that env. When
no binary is found (or `--export-only` is given), the stage writes the
survey/scene/xyz and the exact command, records `"simulated": false` in the
scene block, and exits 0 — so a dataset can be prepared on a machine without
HELIOS and simulated later by running the recorded command from
`plot_placement/helios/`.

```
conda env create -n helios -c conda-forge helios   # provides `helios`
```

## Notes

- The polygon-mesh (`objloader`) input pathway needs the mesh export of
  item W9 and is not implemented yet.
- The acquisition cloud is written as-is from HELIOS (LAS 1.4, HELIOS
  point format with `hitObjectId`, `heliosAmplitude`, …); convert it to the
  canonical schema yourself if you need the Section 8.3 dimensions.
- HELIOS resolves the scene's xyz path relative to its CWD; the stage runs
  HELIOS with CWD = `plot_placement/helios/`, so the recorded command works
  from that directory unchanged.
