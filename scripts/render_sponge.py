#!/usr/bin/env python3
"""
Render the random nanoporous W sponge with its cascade damage on top.

The sponge (data.W, all atoms) is drawn as a see-through surface; the defects left
by the four 10 keV cascades (Wigner-Seitz on final.dump vs ref.dump) are drawn as
spheres inside it: vacancies red, interstitials blue. Uses the free OVITO Python
module (two pipelines in one scene), so OVITO Pro is not needed.

Usage (from the repo root, venv active):
  python scripts/render_sponge.py lammps/08_sponge/L40_lam16_seed1 figures/sponge_defects.png
  python scripts/render_sponge.py <run> <out.png> --slice     # thin slab instead
"""
import argparse
import math

from ovito.io import import_file
from ovito.modifiers import (ConstructSurfaceModifier, ExpressionSelectionModifier,
                             DeleteSelectedModifier, WignerSeitzAnalysisModifier,
                             ComputePropertyModifier, SliceModifier)
from ovito.pipeline import FileSource
from ovito.vis import Viewport, TachyonRenderer, OpenGLRenderer


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run")
    ap.add_argument("out")
    ap.add_argument("--slice", action="store_true",
                    help="show a 3 nm slab instead of the whole sponge")
    ap.add_argument("--z", type=float, default=None,
                    help="slab height in Angstrom (default: through the most damaged cascade)")
    ap.add_argument("--size", default="1920x1080")
    ap.add_argument("--fast", action="store_true", help="OpenGL instead of Tachyon")
    a = ap.parse_args()
    w, h = (int(x) for x in a.size.split("x"))

    # --- sponge -------------------------------------------------------------
    sponge = import_file(f"{a.run}/data.W", atom_style="atomic")
    L = sponge.source.data.cell[0, 0]
    zc = a.z
    if zc is None:
        zc = float(open(f"{a.run}/points.txt").read().split("\n")[1].split()[3])
    if a.slice:
        sponge.modifiers.append(SliceModifier(normal=(0, 0, 1), distance=zc,
                                              slab_width=30))
        sponge.modifiers.append(ComputePropertyModifier(output_property="Radius",
                                                        expressions=["1.37"]))
        sponge.modifiers.append(ComputePropertyModifier(
            output_property="Color", expressions=["0.16", "0.55", "0.85"]))
    else:
        surf = ConstructSurfaceModifier(method=ConstructSurfaceModifier.Method.AlphaShape,
                                        radius=4.0, smoothing_level=8)
        sponge.modifiers.append(surf)
        surf.vis.surface_color = (0.55, 0.72, 0.92)
        surf.vis.surface_transparency = 0.72
        surf.vis.show_cap = False
        surf.vis.highlight_edges = False
        sponge.compute()
        sponge.source.data.particles.vis.enabled = False
    sponge.source.data.cell.vis.rendering_color = (0.45, 0.45, 0.45)
    sponge.source.data.cell.vis.line_width = 1.5
    sponge.add_to_scene()

    # --- defects ------------------------------------------------------------
    dfx = import_file(f"{a.run}/final.dump")
    ws = WignerSeitzAnalysisModifier()
    ws.reference = FileSource()
    ws.reference.load(f"{a.run}/ref.dump")
    dfx.modifiers.append(ws)
    dfx.modifiers.append(ExpressionSelectionModifier(expression="Occupancy == 1"))
    dfx.modifiers.append(DeleteSelectedModifier())
    dfx.modifiers.append(ComputePropertyModifier(
        output_property="Color",
        expressions=["Occupancy == 0 ? 0.90 : 0.20",
                     "Occupancy == 0 ? 0.20 : 0.45",
                     "Occupancy == 0 ? 0.20 : 0.95"]))
    dfx.modifiers.append(ComputePropertyModifier(output_property="Radius",
                                                 expressions=["3.0"]))
    if a.slice:
        dfx.modifiers.append(SliceModifier(normal=(0, 0, 1), distance=zc,
                                           slab_width=30))
    d = dfx.compute()
    occ = d.particles["Occupancy"]
    print(f"defect sites shown: {int((occ == 0).sum())} vacancies, "
          f"{int((occ >= 2).sum())} interstitial sites")
    dfx.source.data.cell.vis.enabled = False
    dfx.add_to_scene()

    # --- camera -------------------------------------------------------------
    if a.slice:
        vp = Viewport(type=Viewport.Type.Top)
    else:
        vp = Viewport(type=Viewport.Type.Perspective,
                      camera_dir=(-1.0, -0.75, -0.6), fov=math.radians(30))
    vp.zoom_all(size=(w, h))
    renderer = OpenGLRenderer() if a.fast else TachyonRenderer(
        ambient_occlusion=True, ambient_occlusion_brightness=0.8, shadows=False,
        antialiasing_samples=8)
    vp.render_image(size=(w, h), filename=a.out, background=(0, 0, 0),
                    renderer=renderer)
    print(f"Wrote {a.out}")


if __name__ == "__main__":
    main()
