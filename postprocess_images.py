"""
ParaView batch script — aerodynamicHeating CHT images
Smooth contours via CellDatatoPointData + Interpolate Points.
Geometry: cylinder extruded along z (0→1 m), cross-section in x-y.
  fluid: x=[-0.5,0.5] y=[-0.25,0.25] z=[0,1]
  solid: x=[-0.03,0.03] y=[-0.03,0.03] z=[0,1]
All slices at z=0.5 midplane, camera parallel-projection along -z.
"""
from paraview.simple import *
import os

CASE_DIR = "/home/andrew/openfoam_jobs/openfoam-aerodynamicHeating"
IMG_DIR  = os.path.join(CASE_DIR, "images")
os.makedirs(IMG_DIR, exist_ok=True)

# ── helpers ──────────────────────────────────────────────────────────────────

def new_view(size=(1600, 900)):
    v = CreateRenderView()
    v.ViewSize = list(size)
    v.Background = [0.15, 0.15, 0.18]
    return v

def ortho_camera(v, cx, cy, half_w, half_h, z_eye=5.0, z_focus=0.5):
    """Parallel projection along -z."""
    v.CameraParallelProjection = 1
    v.CameraPosition    = [cx, cy, z_eye]
    v.CameraFocalPoint  = [cx, cy, z_focus]
    v.CameraViewUp      = [0, 1, 0]
    v.CameraParallelScale = max(half_w, half_h) * 1.05

def colorbar(dp, lut, title, v, pos=(0.87, 0.05), length=0.85):
    dp.SetScalarBarVisibility(v, True)
    cb = GetScalarBar(lut, v)
    cb.Title = title
    cb.ComponentTitle = ""
    cb.TitleFontSize = 16
    cb.LabelFontSize = 13
    cb.Position  = list(pos)
    cb.ScalarBarLength = length

def smooth(src):
    """Convert cell data → point data for smooth shading."""
    c2p = CellDatatoPointData(Input=src)
    c2p.ProcessAllArrays = 1
    return c2p

def save(v, name):
    p = os.path.join(IMG_DIR, name)
    SaveScreenshot(p, v, ImageResolution=v.ViewSize)
    print(f"Saved {p}")

# ── load ─────────────────────────────────────────────────────────────────────

foam = OpenFOAMReader(FileName=os.path.join(CASE_DIR, "aerodynamicHeating.foam"))
foam.MeshRegions = ["/fluid/internalMesh", "/solid/internalMesh"]
foam.CellArrays  = ["T", "U", "p", "rho"]
foam.UpdatePipeline()

scene = GetAnimationScene()
scene.AnimationTime = 1.0

# ── regions + smooth ─────────────────────────────────────────────────────────

fluid_blk = ExtractBlock(Input=foam)
fluid_blk.Selectors = ["/Root/fluid"]

solid_blk = ExtractBlock(Input=foam)
solid_blk.Selectors = ["/Root/solid"]

# ── Mach calculator ───────────────────────────────────────────────────────────

mach_calc = Calculator(Input=fluid_blk)
mach_calc.ResultArrayName = "Mach"
mach_calc.Function = "mag(U) / sqrt(1.4 * 287.0 * T)"
mach_calc.AttributeType = "Cell Data"

# ── z=0.5 slice then smooth ──────────────────────────────────────────────────

def zslice(src, z=0.5):
    sl = Slice(Input=src)
    sl.SliceType = "Plane"
    sl.SliceType.Normal = [0, 0, 1]
    sl.SliceType.Origin = [0, 0, z]
    sl.SliceOffsetValues = [0.0]
    return sl

fl_mach_slice  = smooth(zslice(mach_calc))
fl_T_slice     = smooth(zslice(fluid_blk))
sol_T_slice    = smooth(zslice(solid_blk))

# ── IMAGE 1: Mach ─────────────────────────────────────────────────────────────

v1 = new_view()
dp1 = Show(fl_mach_slice, v1)
dp1.Representation = "Surface"
ColorBy(dp1, ("POINTS", "Mach"))
lut1 = GetColorTransferFunction("Mach")
lut1.ApplyPreset("Rainbow Desaturated", True)
lut1.RescaleTransferFunction(0.0, 3.5)
colorbar(dp1, lut1, "Mach  [-]", v1)
ortho_camera(v1, 0, 0, 0.52, 0.27)
Render(v1)
save(v1, "fluid_Mach_t1.png")

# ── IMAGE 2: Fluid T ──────────────────────────────────────────────────────────

v2 = new_view()
dp2 = Show(fl_T_slice, v2)
dp2.Representation = "Surface"
ColorBy(dp2, ("POINTS", "T"))
lut2 = GetColorTransferFunction("T")
lut2.ApplyPreset("Black-Body Radiation", True)
lut2.RescaleTransferFunction(250.0, 850.0)
colorbar(dp2, lut2, "T  [K]", v2)
ortho_camera(v2, 0, 0, 0.52, 0.27)
Render(v2)
save(v2, "fluid_T_t1.png")

# ── IMAGE 3: Wall heat flux ────────────────────────────────────────────────────
# patch is a cylindrical surface; show z=0.5 cross-section contour
# by slicing at z=0.5 and showing the point on the patch boundary.
# Simpler: load the patch, smooth it, render isometric 3D view.

foam2 = OpenFOAMReader(FileName=os.path.join(CASE_DIR, "aerodynamicHeating.foam"))
foam2.MeshRegions = ["/fluid/patch/fluidToSolid"]
foam2.CellArrays  = ["wallHeatFlux"]
foam2.UpdatePipeline()
scene.AnimationTime = 1.0

patch_smooth = smooth(foam2)

# wallHeatFlux: show circumferential variation by looking slightly oblique so
# the cylindrical surface is visible. Parallel projection, tight zoom.
# Cylinder: x=[-0.03,0.03] y=[-0.03,0.03] z=[0,1]. Tilt 20° off z-axis.
v3 = new_view(size=(500, 1200))
dp3 = Show(patch_smooth, v3)
dp3.Representation = "Surface"
dp3.BackfaceRepresentation = "Follow Frontface"
ColorBy(dp3, ("POINTS", "wallHeatFlux"))
lut3 = GetColorTransferFunction("wallHeatFlux")
lut3.ApplyPreset("Cool to Warm", True)
lut3.RescaleTransferFunction(-5e6, 0.0)
colorbar(dp3, lut3, "q_w  [W/m²]", v3)
# Slightly oblique so faces show: tilt in x and y by ~0.12 m off z-axis
v3.CameraParallelProjection = 1
v3.CameraPosition    = [-0.12, -0.12, 4.0]
v3.CameraFocalPoint  = [0.0,   0.0,   0.5]
v3.CameraViewUp      = [0, 0, 1]
v3.CameraParallelScale = 0.23   # half-height=0.23m; view 500x1200 → z spans ~1.1m
Render(v3)
save(v3, "fluid_wallHeatFlux_t1.png")

# ── IMAGE 4: Solid T ──────────────────────────────────────────────────────────
# Solid cross-section at z=0.5; x=[-0.03,0.03] y=[-0.03,0.03]

v4 = new_view(size=(900, 800))
dp4 = Show(sol_T_slice, v4)
dp4.Representation = "Surface"
ColorBy(dp4, ("POINTS", "T"))
lut4 = GetColorTransferFunction("T")
lut4.ApplyPreset("Black-Body Radiation", True)
lut4.RescaleTransferFunction(250.0, 850.0)
colorbar(dp4, lut4, "T  [K]", v4)
ortho_camera(v4, 0, 0, 0.035, 0.035)
Render(v4)
save(v4, "solid_T_t1.png")

# ── IMAGE 5: Mesh midplane ────────────────────────────────────────────────────

scene.AnimationTime = 0.01
foam3 = OpenFOAMReader(FileName=os.path.join(CASE_DIR, "aerodynamicHeating.foam"))
foam3.MeshRegions = ["/fluid/internalMesh", "/solid/internalMesh"]
foam3.UpdatePipeline()

sl_mesh = zslice(foam3)
v5 = new_view(size=(1600, 900))
dp5 = Show(sl_mesh, v5)
dp5.Representation = "Surface With Edges"
dp5.EdgeColor    = [0.2, 0.2, 0.25]
dp5.AmbientColor = [0.75, 0.80, 0.90]
dp5.DiffuseColor = [0.75, 0.80, 0.90]
# Zoom around body: body radius ~0.03 m, show ±0.15 m around origin
ortho_camera(v5, 0, 0, 0.10, 0.06)
Render(v5)
save(v5, "mesh_midplane.png")

print("All done.")
