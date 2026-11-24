"""Rendered views of the drop at chosen times, with ParaView (offscreen).

Usage (on smartsimet, ParaView 6):
    pvbatch6 renderDrop.py <caseDir> <outDir> <chargeMax> <t1> [<t2> ...]      (times in t_ic)

The case is an axisymmetric wedge with the axis along x. The interface (alpha.phase1 = 0.5) in
the plane z = 0 is swept about the axis, which gives the surface of the drop. The view is from
the side, with a parallel projection, so the outline of the image is the meridian outline of the
drop and all images have the same scale (the image is 4.5 radii wide and 2.7 radii high).

The surface is coloured by the free charge density rhoE at the interface, from blue (negative)
through light grey (none) to red (positive). The colour range is -chargeMax to +chargeMax.
With chargeMax = 0 the largest magnitude found at the chosen times is used, and it is printed,
so that a second case can be rendered with the same range.

Writes <outDir>/drop_<time in t_ic>.png, one image per time, with a transparent background.
"""
import os
import sys

from paraview.simple import *  # noqa: F401,F403

R = 0.1                      # drop radius in the units of the case
SIZE = [900, 540]            # pixels
HALF_HEIGHT = 1.35 * R       # half of the height of the view


def main():
    case, out = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    charge_max = float(sys.argv[3])
    want = [float(v) for v in sys.argv[4:]]
    tic = None
    for line in open(os.path.join(case, "caseParameters")):
        parts = line.split()
        if parts and parts[0] == "tic":
            tic = float(parts[1])
    os.makedirs(out, exist_ok=True)
    foam = os.path.join(case, "case.foam")
    open(foam, "a").close()

    reader = OpenFOAMReader(registrationName="case", FileName=foam)
    reader.CellArrays = ["alpha.phase1", "rhoE"]
    reader.SkipZeroTime = 0
    reader.UpdatePipelineInformation()
    stored = list(reader.TimestepValues)
    times = [min(stored, key=lambda s: abs(s - w * tic)) for w in want]

    # interface in the meridian plane, as a line with the charge density on it
    nodal = CellDatatoPointData(Input=reader)
    cut = Slice(Input=nodal)
    cut.SliceType = "Plane"
    cut.SliceType.Origin = [0.0, 0.0, 0.0]
    cut.SliceType.Normal = [0.0, 0.0, 1.0]
    line = Contour(Input=cut)
    line.ContourBy = ["POINTS", "alpha.phase1"]
    line.Isosurfaces = [0.5]
    # one connected line (coincident points merged), so that the swept surface is shaded smoothly
    poly = Clean(Input=ExtractSurface(Input=MergeBlocks(Input=line)))
    sweep = RotationalExtrusion(Input=poly)
    sweep.RotationAxis = [1.0, 0.0, 0.0]
    sweep.Resolution = 180
    sweep.Angle = 360.0
    sweep.Capping = 0
    make_normals = globals().get("SurfaceNormals") or globals().get("GenerateSurfaceNormals")
    surface = make_normals(Input=sweep)

    found = 0.0
    for t in times:
        surface.UpdatePipeline(t)
        lo, hi = surface.PointData["rhoE"].GetRange()
        found = max(found, abs(lo), abs(hi))
    print("largest charge density at these times %g" % found)
    if charge_max <= 0:
        charge_max = found
    print("chargeMax %g" % charge_max)

    view = GetActiveViewOrCreate("RenderView")
    view.ViewSize = SIZE
    view.OrientationAxesVisibility = 0
    view.UseColorPaletteForBackground = 0
    view.BackgroundColorMode = "Single Color"
    view.Background = [1.0, 1.0, 1.0]
    disp = Show(surface, view)
    ColorBy(disp, ("POINTS", "rhoE"))
    lut = GetColorTransferFunction("rhoE")
    lut.AutomaticRescaleRangeMode = "Never"
    lut.ColorSpace = "RGB"
    lut.RGBPoints = [-charge_max, 0.122, 0.310, 0.659,      # blue  #1F4FA8
                     0.0, 0.86, 0.86, 0.86,                 # light grey
                     charge_max, 0.894, 0.102, 0.110]       # red   #E41A1C
    disp.SetScalarBarVisibility(view, False)
    disp.Specular = 0.30
    disp.SpecularPower = 40.0
    disp.Ambient = 0.25
    disp.Diffuse = 0.80

    # side view: the axis of the drop (x) runs to the right in the image. The first Render of
    # paraview.simple resets the camera, so it is made before the camera is set.
    Render(view)
    view.CameraParallelProjection = 1
    view.CameraFocalPoint = [0.0, 0.0, 0.0]
    view.CameraPosition = [0.0, 0.0, 1.0]
    view.CameraViewUp = [0.0, 1.0, 0.0]
    view.CameraParallelScale = HALF_HEIGHT

    scene = GetAnimationScene()
    scene.UpdateAnimationUsingDataTimeSteps()
    for w, t in zip(want, times):
        scene.AnimationTime = t
        view.ViewTime = t
        Render(view)
        name = os.path.join(out, "drop_%.2f.png" % (t / tic))
        SaveScreenshot(name, view, ImageResolution=SIZE, TransparentBackground=1)
        print("written %s (asked %.2f, stored %.3f t_ic)" % (name, w, t / tic))


main()
