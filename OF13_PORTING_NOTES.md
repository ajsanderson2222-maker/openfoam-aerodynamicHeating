# OF13 Porting Notes — aerodynamicHeating CHT (hisa)

Original example targets OpenFOAM 4.x. Below documents every change made to get hisa's `multiRegionSolver` (fluid=hisa, solid=thermalSolid) running on OpenFOAM 13.

## 1. Case dictionary changes

### `system/controlDict`
- `application multiRegionSolver;` (unchanged).
- `regions { fluid { solver hisa; libs ("libhisaModule.so"); } solid { solver thermalSolid; libs ("libthermalSolidModule.so"); } }` retained — hisa's multiRegionSolver needs this.
- Added a parallel `regionSolvers` block so `decomposePar -allRegions` works on OF13:
  ```
  regionSolvers { fluid fluid; solid solid; }
  ```
- `wallHeatFlux` function object moved from solid side → fluid side. OF13's `wallHeatFlux` no longer supports `kappaMethod solidThermo`; it requires a `thermophysicalTransportModel` on the patch's owning mesh. Switched to:
  ```
  wallHeatFlux { type wallHeatFlux; region fluid; patches (fluidToSolid); }
  ```

### `system/{fluid,solid,}/decomposeParDict`
- All three set to `numberOfSubdomains 4;` and `method scotch;`.
- `decomposePar -allRegions -force` used to (re)create `processor*` dirs cleanly. Wipe `processor*` before re-decomposing if changing proc count.

### `system/fluid/snappyHexMeshDict`
- OF13 requires explicit `file "X.stl";` inside each `geometry` entry. Added to all geometry entries (`Cut_Geometry.stl`, `MeshRefinement.stl`, `MeshRefinement003.stl`).

### `system/solid/snappyHexMeshDict`
- Same fix: added `file "Common_Geometry.stl";` to geometry entry.

### `system/fluid/blockMeshDict` & `system/solid/blockMeshDict`
- OF13 snappy errors with "mesh not fully 3D — empty patches" unless background mesh exposes a 3D patch. Added an explicit `allBoundary { type patch; faces ( ... ); }` covering the box faces.

### `system/fluid/surfaceFeatureExtractDict` & `system/solid/surfaceFeatureExtractDict`
- `surfaceFeatureExtract` was renamed/reworked in OF13. Now use `surfaceFeatures` with a new dict syntax:
  ```
  Common_Geometry.stl
  {
      surfaces ("Common_Geometry.stl");
      includedAngle 150;
      writeObj yes;
  }
  ```
  Equivalent for each STL on the fluid side.

### `system/fluid/extrudeMeshDict` & `system/solid/extrudeMeshDict`
- OF13 moved `nLayers` and `expansionRatio` inside the model-coeffs sub-dict. Added both keywords inside `linearDirectionCoeffs { ... }`.

### `system/fluid/createPatchDict` & `system/solid/createPatchDict`
- `patchToPatch` type renamed: `nearestPatchFace` → `nearest`.

### `system/solid/fvSchemes`
- `ddtSchemes { default steadyState; }` (was `Euler`). Two reasons:
  1. Aerodynamic heating reaches CHT equilibrium; transient solid response is not the goal.
  2. With `Euler`, hisa's `thermalSolidModule` builds a `pimpleControl` whose destructor crashes in OF13 (see source-code section). `steadyState` makes the module build a `simpleControl` instead.
- `laplacianSchemes` keeps the literal key `laplacian(alpha,h)` — hisa's solveSolid.H uses that string regardless of whether the energy variable is `h` or `e` internally.

### `system/solid/fvSolution`
- Renamed solver block `h` → `e` (and `hFinal` → `eFinal`) because we use `sensibleInternalEnergy` (Cv).
- Renamed control block `PIMPLE` → `SIMPLE` to match the steady-state solid control.

### `constant/solid/thermophysicalProperties`
- `transport constIso` → `constIsoSolid`
- `thermo hConst` → `eConst`
- `energy sensibleEnthalpy` → `sensibleInternalEnergy`
- `Cp` → `Cv`
  (Standard rename for OF13 solid thermo with internal-energy formulation.)

### Top-level symlinks added in the case
hisa's `thermalSolidModule` uses OF13's `createMesh.H` which reads the **default** region mesh (`constant/polyMesh`), not `constant/solid/polyMesh`. To support that:
```
constant/polyMesh                  -> constant/solid/polyMesh
constant/thermophysicalProperties  -> constant/solid/thermophysicalProperties
system/fvSchemes                   -> system/solid/fvSchemes
system/fvSolution                  -> system/solid/fvSolution
0/T, 0/U, 0/p                      -> 0/solid/T, 0/solid/U, 0/solid/p
```
Note: this is needed in addition to the source-code change that puts the mesh under the proper region name (see next section). The symlinks let early IO that still uses the default region resolve.

## 2. hisa source-code changes (then `wmake`)

All edits inside `/home/andrew/hisa/`.

### `src/modules/thermalSolid/thermalSolidModule.H`
Added include + member for OF13's `solidThermophysicalTransportModel`:
```cpp
#if FOUNDATION >= 11
#include "solidThermophysicalTransportModel.H"
#endif
...
#if FOUNDATION >= 11
autoPtr<solidThermophysicalTransportModel> thermophysicalTransport_;
#endif
```

### `src/modules/thermalSolid/createFields.H`
1. After creating `thermo_`, also create the transport model (it auto-registers on the mesh registry; required by OF13 `coupledTemperature` BC):
   ```cpp
   #if FOUNDATION >= 11
   thermophysicalTransport_ = solidThermophysicalTransportModel::New(thermo);
   #endif
   ```
2. `fvConstraints` is a `DemandDrivenMeshObject` in OF13, so creating one with `new fvConstraints(mesh)` and storing in an `autoPtr` causes "Attempt to checkout and delete object fvConstraints not owned by registry" when the mesh destructs. Replaced for OF13 with the singleton `New()` accessor (mirrors how `fvModels` was already handled):
   ```cpp
   #if FOUNDATION >= 11
   solidConstraints_.reset(&fvConstraints::New(mesh));
   #elif FOUNDATION >= 9
   solidConstraints_.set(new fvConstraints(mesh));
   #endif
   ```

### `src/modules/thermalSolid/thermalSolidModule.C` — `initialise()`
Three problems in the OF >= 10 branch:
1. `#include "createMesh.H"` creates a **local** `fvMesh mesh` — the persistent `mesh_` autoPtr (used everywhere else in the class via `mesh_()`) is never set, causing null-deref in `timeStepScaling()` and `setSolidFields.H`.
2. `createMesh.H` registers the mesh under `fvMesh::defaultRegion` ("region0"), so the function object subsystem can't find region "solid".
3. `maxDi_` is referenced in `timeStepScaling()` (called before `beginTimeStep()`) but only ever initialized inside `beginTimeStep()` → NaN on first step → SIGFPE.

Replaced the `createMesh.H` include with explicit construction into `mesh_`, naming the mesh region with `name()`:
```cpp
#if FOUNDATION >= 10
Info << "Create mesh " << name() << " for time = " << runTime.name() << nl << endl;
mesh_.reset
(
    new fvMesh
    (
        IOobject
        (
            name(),                 // "solid" instead of defaultRegion
            runTime.name(),
            runTime,
            IOobject::MUST_READ
        )
    )
);
fvMesh& mesh = mesh_();             // alias for the rest of initialise()
#else
#include "createDynamicFvMesh.H"
#endif
```
At the end of `initialise()`, also seed `maxDi_` and `firstOuterCorrector_`:
```cpp
maxDi_ = time_.controlDict().lookupOrDefault<scalar>("maxDi", GREAT);
firstOuterCorrector_ = true;
```

### `src/modules/thermalSolid/Make/options`
Added the new include paths and link libs for the OF13 solid transport model:
```
-I$(LIB_SRC)/ThermophysicalTransportModels/solid/lnInclude
-I$(LIB_SRC)/ThermophysicalTransportModels/thermophysicalTransportModel/lnInclude
...
-lsolidThermophysicalTransportModels
-lthermophysicalTransportModel
```

Rebuild after edits:
```
cd ~/hisa/src/modules/thermalSolid && wmake
```

### `applications/multiRegionSolver/multiRegionSolver.C`
1. Added missing include:
   ```cpp
   #include "simpleControl.H"
   ```
2. The outer corrector loop only handled `pimpleControl` vs `pseudotimeControl`. With our steady-state solid using `simpleControl`, the `else` branch did `refCast<pseudotimeControl>` → abort. Added an explicit `simpleControl` branch that does exactly one solid `outerIteration()` per outer time step (do not call `simpleControl::loop(runTime)` — in OF13 that advances `runTime` and would skip to `endTime` after the first step):
   ```cpp
   List<label> sweepCount(solvers.size(), 0);
   ...
   else if (isA<simpleControl>(solvers[i].solnControl()))
   {
       done[i] = (done[i] || sweepCount[i] >= 1);
       sweepCount[i]++;
   }
   ```
   `sweepCount` is declared inside the per-time-step block, so it resets each time step.

Rebuild:
```
cd ~/hisa/applications/multiRegionSolver && wmake
```

## 3. Workflow summary

```
# After edits above, rebuild hisa
( cd ~/hisa/src/modules/thermalSolid && wmake )
( cd ~/hisa/applications/multiRegionSolver && wmake )

# Mesh + decompose
blockMesh, surfaceFeatures, snappyHexMesh, extrudeMesh, createPatch
                                  per region as in Allmesh
decomposePar -allRegions -force

# Run
mpirun -np 4 multiRegionSolver -parallel > log.multiRegionSolver 2>&1
```

## 4. Root-cause summary

| Symptom | OF13 change |
|---------|-------------|
| `Attempt to checkout and delete object fvConstraints not owned by registry` | `fvConstraints` became a `DemandDrivenMeshObject`; must use `New()`, not `new` |
| `Cannot find file "points" in directory "polyMesh"` | hisa uses `createMesh.H` which reads default region; OF13 needs explicit region name in `IOobject` |
| `SIGFPE in timeStepScaling` | `maxDi_` never initialized before first call |
| `request for objectRegistry solid ... failed (available: region0)` | mesh constructed with `defaultRegion` not module name |
| `Unable to find thermophysicalTransportModel` | OF13 split solid thermo → separate `solidThermophysicalTransportModel` that must be constructed and registered |
| `Attempt to cast type simpleControl to type pseudotimeControl` | OF13 `simpleControl` returned by steady-state solid path; multiRegionSolver had no branch for it |
| `keyword SIMPLE is undefined` (after switching solid to steady) | OF13 reads control block matching solnControl type (`SIMPLE`, not `PIMPLE`) |
| Sim exits after one time step | OF13 `simpleControl::loop(Time&)` increments `runTime`; do not call it inside an inner corrector loop |
| `keyword file undefined` (snappy/surfaceFeatures) | OF13 syntax tightened — explicit `file` keyword required |
| `nLayers undefined in linearDirectionCoeffs` | OF13 moved these inside the model coeffs sub-dict |
| `Unknown patchToPatch type nearestPatchFace` | renamed `nearest` in OF13 |
| `Unknown transport type constIso` / `Unknown thermo type hConst` (solid) | OF13 renamed: `constIsoSolid`, `eConst` + `sensibleInternalEnergy` + `Cv` |
| `wallHeatFlux ... kappaMethod solidThermo` not honored | OF13 `wallHeatFlux` requires `thermophysicalTransportModel`; move the function object to the fluid side |
