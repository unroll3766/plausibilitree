"""
skeleton_viewer.py: 3D viewer for a tree skeleton JSON (spec Section 6.6,
item W26 — notes.md "Helper: Tree skeleton viewer").

GUI (Tkinter + matplotlib 3D pane, same pattern as scene_editor.py):

    python skeleton_viewer.py examples/plot_demo/individual_trees/plot_demo_001/textual/plot_demo_001_trimmed_skeleton.json
    python skeleton_viewer.py examples/plot_demo        # page through the plot's trees

Toggles: radius (true tapered cylinders instead of polylines), branch-ID
labels at segment midpoints, branch-angle labels (each branch's angle from
its parent stem at the joint, degrees), branch-order colorization (with
legend). Wheel = zoom, mouse drag = rotate, R / Reset view restores the
camera. "Render" writes the current view to <skeleton>_view.png/.jpeg next
to the input JSON unless another path is chosen — the rendered image is the
only output file.

Headless core (display-free, test-covered); render without opening the GUI:

    python skeleton_viewer.py <skeleton.json> --render out.png
"""

from __future__ import annotations

import argparse
import json
import os

import numpy as np

# branch-order colors (order 0 = trunk); orders past 5 fall back to grey
ORDER_COLORS = {0: "#8B5A2B", 1: "#A0522D", 2: "#2E6DA4", 3: "#3A8C4A",
                4: "#8E44AD", 5: "#B8860B"}
FALLBACK_COLOR = "#555555"
CYLINDER_SIDES = 8


def order_color(order: int) -> str:
    return ORDER_COLORS.get(int(order), FALLBACK_COLOR)


# ---------------------------------------------------------------------------
# headless core
# ---------------------------------------------------------------------------

PARQUET_PREFIX = "dataset://"


def load_skeleton(path: str) -> dict:
    """Load and minimally validate a skeleton JSON (raw or trimmed), or a
    dataset:// pseudo-path into a parquet-mode plot partition (item W35)."""
    if path.startswith(PARQUET_PREFIX):
        import dataset_store
        plot_dir, uid, stage = path[len(PARQUET_PREFIX):].rsplit("/", 2)
        sk = dataset_store.skeleton_from_elements(plot_dir, uid, stage)
        if not sk.get("trunk", {}).get("polylines"):
            raise ValueError(f"{path}: no skeleton geometry in the partition")
        return sk
    with open(path) as fh:
        sk = json.load(fh)
    if not isinstance(sk, dict) or "trunk" not in sk \
            or "polylines" not in sk.get("trunk", {}):
        raise ValueError(f"{path}: not a skeleton JSON (no trunk.polylines)")
    return sk


def _stem_direction_at(polys, stem_index: int, height_m: float):
    """Unit direction of stem polyline `stem_index` at `height_m` (the
    segment whose z-span brackets it, else the whole polyline)."""
    if not (0 <= stem_index < len(polys)):
        return None
    pts = np.asarray(polys[stem_index], dtype=float)
    if len(pts) < 2:
        return None
    for k in range(len(pts) - 1):
        z0, z1 = float(pts[k, 2]), float(pts[k + 1, 2])
        if min(z0, z1) - 1e-9 <= height_m <= max(z0, z1) + 1e-9:
            d = pts[k + 1] - pts[k]
            n = np.linalg.norm(d)
            return d / n if n > 1e-12 else None
    d = pts[-1] - pts[0]
    n = np.linalg.norm(d)
    return d / n if n > 1e-12 else None


def skeleton_segments(skel: dict) -> list:
    """Flat segment list for rendering.

    Each segment: {uid, order, points (N,3), radii (N,), kind: 'stem' |
    'branch', angle_deg (branches only: angle from the parent stem)}.
    Stem polylines get the SST taper radius r(z) = base_radius_m * (1 - z /
    height_m) per point (the same frustum the volume checks use); branches
    taper linearly from their recorded radius_m to a small tip radius.
    """
    from stem_map import polyline_orders
    trunk = skel.get("trunk", {})
    polys = trunk.get("polylines", [])
    orders = polyline_orders(skel)
    height_m = float(skel.get("height_m") or 1.0) or 1.0
    base_r = float(skel.get("base_radius_m") or 0.05)

    segs = []
    for i, pl in enumerate(polys):
        pts = np.asarray(pl, dtype=float)
        if len(pts) < 2:
            continue
        order = int(orders[i]) if i < len(orders) else 0
        radii = np.maximum(base_r * (1.0 - pts[:, 2] / height_m), 1e-3)
        segs.append({"uid": f"T{i:02d}", "order": order, "points": pts,
                     "radii": radii, "kind": "stem", "angle_deg": None,
                     "stem_index": i})
    for j, b in enumerate(skel.get("branches", []) or []):
        base = np.asarray(b["base"], dtype=float)
        tip = np.asarray(b["tip"], dtype=float)
        r = float(b.get("radius_m", base_r * 0.1))
        si = int(b.get("stem_index", 0))
        angle = None
        parent = _stem_direction_at(polys, si, float(b.get("height_m", 0.0)))
        v = tip - base
        nv = np.linalg.norm(v)
        if parent is not None and nv > 1e-9:
            cos = float(np.clip((v @ parent) / (nv * np.linalg.norm(parent)),
                                -1.0, 1.0))
            angle = float(np.degrees(np.arccos(cos)))
        segs.append({"uid": str(b.get("branch_uid", f"B{j:03d}")),
                     "order": int(b.get("branch_order", 1)),
                     "points": np.vstack([base, tip]),
                     "radii": np.array([r, max(r * 0.2, 1e-3)]),
                     "kind": "branch", "angle_deg": angle, "stem_index": si})
    return segs


def _cylinder_quads(p0, p1, r0, r1, n_sides=CYLINDER_SIDES):
    """Quad faces of the (possibly tapered) cylinder from p0 to p1."""
    d = p1 - p0
    length = float(np.linalg.norm(d))
    if length < 1e-12:
        return []
    w = d / length
    a = np.array([1.0, 0.0, 0.0]) if abs(w[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    u = np.cross(w, a)
    u /= np.linalg.norm(u)
    v = np.cross(w, u)
    ang = np.linspace(0.0, 2.0 * np.pi, n_sides, endpoint=False)
    ring0 = p0 + r0 * (np.cos(ang)[:, None] * u + np.sin(ang)[:, None] * v)
    ring1 = p1 + r1 * (np.cos(ang)[:, None] * u + np.sin(ang)[:, None] * v)
    quads = []
    for k in range(n_sides):
        k2 = (k + 1) % n_sides
        quads.append([tuple(ring0[k]), tuple(ring0[k2]),
                      tuple(ring1[k2]), tuple(ring1[k])])
    return quads


def draw_skeleton(ax, skel: dict, *, show_radius: bool = True,
                  show_ids: bool = False, show_angles: bool = False,
                  color_by_order: bool = True):
    """Draw the skeleton into an existing 3D axes. Returns the segment
    list used (handy for tests)."""
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection, Line3DCollection
    segs = skeleton_segments(skel)
    for s in segs:
        s["color"] = order_color(s["order"]) if color_by_order else ORDER_COLORS[0]

    if show_radius:
        polys, colors = [], []
        for s in segs:
            pts, rad = s["points"], s["radii"]
            for k in range(len(pts) - 1):
                r1 = rad[k + 1] if k + 1 < len(rad) else rad[-1]
                for q in _cylinder_quads(pts[k], pts[k + 1], rad[k], r1):
                    polys.append(q)
                    colors.append(s["color"])
        if polys:
            ax.add_collection3d(Poly3DCollection(polys, facecolors=colors,
                                                 edgecolors="none", alpha=0.95))
    else:
        lines = [[tuple(p) for p in s["points"]] for s in segs]
        ax.add_collection3d(Line3DCollection(
            lines, colors=[s["color"] for s in segs], linewidths=1.5))

    for s in segs:
        mid = s["points"][len(s["points"]) // 2]
        if show_ids:
            ax.text(*mid, s["uid"], fontsize=6, color="black")
        if show_angles and s["kind"] == "branch" and s["angle_deg"] is not None:
            ax.text(*mid, f"{s['angle_deg']:.0f} deg", fontsize=6, color="red")

    allpts = np.vstack([s["points"] for s in segs]) if segs \
        else np.zeros((1, 3))
    lo, hi = allpts.min(axis=0), allpts.max(axis=0)
    span = np.maximum(hi - lo, 1e-6)
    # pad degenerate axes (a perfectly straight skeleton has a zero span in
    # some dimension) so the transform never goes singular
    ctr = (lo + hi) / 2.0
    half = span / 2.0 * 1.05 + 1e-3
    ax.set_xlim(ctr[0] - half[0], ctr[0] + half[0])
    ax.set_ylim(ctr[1] - half[1], ctr[1] + half[1])
    ax.set_zlim(ctr[2] - half[2], ctr[2] + half[2])
    ax.set_box_aspect(span)
    ax.set_xlabel("x (m)")
    ax.set_ylabel("y (m)")
    ax.set_zlabel("z (m)")
    if color_by_order:
        from matplotlib.lines import Line2D
        present = sorted({s["order"] for s in segs})
        ax.legend(handles=[Line2D([], [], color=order_color(o), lw=3,
                                  label=f"order {o}") for o in present],
                  loc="upper left", fontsize=8)
    return segs


def build_figure(skel: dict, *, title: str = "", **toggles):
    """Build a fresh matplotlib Figure with the skeleton drawn (headless-safe
    under the Agg backend)."""
    from matplotlib import pyplot as plt
    fig = plt.figure(figsize=(7, 7), dpi=100)
    ax = fig.add_subplot(111, projection="3d")
    draw_skeleton(ax, skel, **toggles)
    ax.set_title(title)
    return fig


def render_view(fig, out_path: str) -> str:
    """Write the figure to out_path; format from the extension (.png/.jpg/
    .jpeg only)."""
    ext = os.path.splitext(out_path)[1].lower()
    if ext not in (".png", ".jpg", ".jpeg"):
        raise ValueError(f"render format must be .png/.jpg/.jpeg, got {ext!r}")
    fig.savefig(out_path, dpi=150)
    return out_path


def default_render_path(skeleton_path: str, ext: str = ".png") -> str:
    base = os.path.splitext(skeleton_path)[0]
    return base + "_view" + ext


def find_skeletons(path: str) -> list:
    """Skeletons to page through: the file itself, every
    *_raw_skeleton.json / *_trimmed_skeleton.json under a directory, or —
    for a plot directory in parquet dataset mode (item W35) — one
    dataset:// pseudo-path per tree (trimmed stage), read back from the
    plot's elements.parquet partition."""
    if os.path.isfile(path) or path.startswith(PARQUET_PREFIX):
        return [path]
    import dataset_store
    plot_dirs = [path] + [os.path.join(path, d) for d in sorted(os.listdir(path))] \
        if os.path.isdir(path) else []
    pq = [d for d in plot_dirs if os.path.isdir(d)
          and dataset_store.is_parquet_mode(d)]
    if pq:
        out = []
        for d in pq:
            for uid in sorted(dataset_store.tree_id_map(d)):
                out.append(f"{PARQUET_PREFIX}{d}/{uid}/trimmed")
        return out
    out = []
    for root, _dirs, files in os.walk(path):
        for fn in sorted(files):
            if fn.endswith(("_raw_skeleton.json", "_trimmed_skeleton.json")):
                out.append(os.path.join(root, fn))
    return out


# ---------------------------------------------------------------------------
# GUI
# ---------------------------------------------------------------------------

def run_gui(paths: list):
    import tkinter as tk
    from tkinter import ttk, filedialog
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

    class Viewer(tk.Tk):
        def __init__(self):
            super().__init__()
            self.title("skeleton viewer")
            self.paths = paths
            self.index = 0
            self.zoom = 1.0
            self.skel = load_skeleton(paths[0])
            self.home_view = None

            ctl = ttk.Frame(self)
            ctl.pack(side=tk.LEFT, fill=tk.Y, padx=6, pady=6)
            ttk.Label(ctl, text=os.path.basename(paths[0]),
                      wraplength=180).pack(side=tk.TOP)
            self.toggles = {
                "radius": tk.BooleanVar(value=True),
                "ids": tk.BooleanVar(value=False),
                "angles": tk.BooleanVar(value=False),
                "order": tk.BooleanVar(value=True),
            }
            for key, label in (("radius", "Radius (cylinders)"),
                               ("ids", "Branch IDs"),
                               ("angles", "Branch angles"),
                               ("order", "Color by branch order")):
                ttk.Checkbutton(ctl, text=label, variable=self.toggles[key],
                                command=self._redraw).pack(side=tk.TOP,
                                                            anchor="w")
            pager = ttk.Frame(ctl)
            pager.pack(side=tk.TOP, pady=8)
            ttk.Button(pager, text="< Prev",
                       command=lambda: self._step(-1)).pack(side=tk.LEFT)
            ttk.Button(pager, text="Next >",
                       command=lambda: self._step(1)).pack(side=tk.LEFT)
            ttk.Button(ctl, text="Reset view",
                       command=self._reset_view).pack(side=tk.TOP, pady=4)
            ttk.Button(ctl, text="Render...",
                       command=self._render).pack(side=tk.TOP, pady=4)
            self.status = ttk.Label(ctl, text="")
            self.status.pack(side=tk.TOP, pady=8)

            right = ttk.Frame(self)
            right.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)
            self.fig = Figure(figsize=(6.5, 7.0), dpi=100)
            self.ax = self.fig.add_subplot(111, projection="3d")
            self.home_view = (self.ax.elev, self.ax.azim)
            self.canvas = FigureCanvasTkAgg(self.fig, master=right)
            self.canvas.mpl_connect("scroll_event", self._on_scroll)
            self.canvas.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH,
                                             expand=True)
            self.bind("r", lambda e: self._reset_view())
            self._redraw()

        def _step(self, d):
            self.index = (self.index + d) % len(self.paths)
            self.skel = load_skeleton(self.paths[self.index])
            self._redraw()

        def _redraw(self):
            self.ax.clear()
            segs = draw_skeleton(
                self.ax, self.skel,
                show_radius=self.toggles["radius"].get(),
                show_ids=self.toggles["ids"].get(),
                show_angles=self.toggles["angles"].get(),
                color_by_order=self.toggles["order"].get())
            self.ax.set_title(os.path.basename(self.paths[self.index]))
            span = None
            if segs:
                allpts = np.vstack([s["points"] for s in segs])
                span = tuple(float(v) for v in
                             np.maximum(allpts.max(axis=0)
                                        - allpts.min(axis=0), 1e-6))
            self.span = span
            if self.span is not None:
                self.ax.set_box_aspect(self.span, zoom=self.zoom)
            self.canvas.draw_idle()
            self.status.configure(
                text=f"{self.index + 1}/{len(self.paths)} - "
                     f"{len(segs)} segments")

        def _reset_view(self):
            self.zoom = 1.0
            self.ax.view_init(*self.home_view)
            self._redraw()

        def _on_scroll(self, event):
            if event.inaxes is not self.ax or self.span is None:
                return
            self.zoom = float(np.clip(self.zoom * 1.15 ** event.step,
                                      0.3, 12.0))
            self.ax.set_box_aspect(self.span, zoom=self.zoom)
            self.canvas.draw_idle()

        def _render(self):
            sk_path = self.paths[self.index]
            out = filedialog.asksaveasfilename(
                initialfile=os.path.basename(default_render_path(sk_path)),
                defaultextension=".png",
                filetypes=[("PNG", ".png"), ("JPEG", ".jpg .jpeg")])
            if not out:
                return
            render_view(self.fig, out)
            self.status.configure(text=f"rendered -> {out}")

    Viewer().mainloop()


def main():
    ap = argparse.ArgumentParser(
        description="3D viewer for a tree skeleton JSON (spec Section 6.6, "
                    "item W26)")
    ap.add_argument("path", help="skeleton JSON file, or a plot directory "
                                 "to page through its trees")
    ap.add_argument("--render", metavar="OUT",
                    help="headless: render a single skeleton to OUT (.png/.jpg/"
                         ".jpeg) without opening the GUI (a JSON file or a "
                         "dataset:// pseudo-path)")
    ap.add_argument("--no-radius", action="store_true",
                    help="start with polylines instead of cylinders")
    ap.add_argument("--ids", action="store_true", help="show branch IDs")
    ap.add_argument("--angles", action="store_true", help="show branch angles")
    ap.add_argument("--no-order-colors", action="store_true",
                    help="do not colorize by branch order")
    ap.add_argument("--export-json", metavar="DIR", default=None,
                    help="parquet-mode plot dir: re-materialize the Section "
                         "8.2 JSON sidecars from the dataset/ partition into "
                         "DIR (spot checks / debug mode, item W35) and exit")
    args = ap.parse_args()

    if args.export_json:
        import dataset_store
        written = dataset_store.export_plot_json(args.path, args.export_json)
        print(f"exported {len(written)} JSON sidecar(s) from {args.path} "
              f"-> {args.export_json}")
        return

    paths = find_skeletons(args.path)
    if not paths:
        raise SystemExit(f"no skeleton JSON found under {args.path}")

    if args.render:
        if len(paths) != 1:
            raise SystemExit("--render needs a single skeleton JSON file, "
                             f"not a directory ({len(paths)} found)")
        skel = load_skeleton(paths[0])
        fig = build_figure(skel, title=os.path.basename(paths[0]),
                           show_radius=not args.no_radius, show_ids=args.ids,
                           show_angles=args.angles,
                           color_by_order=not args.no_order_colors)
        out = render_view(fig, args.render)
        print(f"rendered {paths[0]} -> {out}")
        return
    run_gui(paths)


if __name__ == "__main__":
    main()
