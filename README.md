# aerodynamicHeating — Supersonic CHT with hisa + thermalSolid

Conjugate heat transfer (CHT) simulation of Mach 2.9 flow over a solid cylinder using hisa's `multiRegionSolver`. Ported from the original hisa 4.x example to **OpenFOAM 13**.

## Flow Conditions

| Parameter | Value |
|-----------|-------|
| Solver | `multiRegionSolver` (hisa fluid + thermalSolid) |
| Mach number | 2.91 |
| Freestream velocity | 1000 m/s |
| Freestream temperature | 293 K |
| Freestream pressure | 100 kPa |
| Recovery temperature (analytical) | 739 K |
| Solid material | Steel-like (κ=80 W/m/K, ρ=8000 kg/m³, Cv=450 J/kg/K) |

## Case Description

3D geometry extruded in z (z = 0→1 m). Circular cylinder cross-section (r ≈ 30 mm) in the x-y plane. Mach 2.9 flow in the +x direction. The fluid–solid interface (`fluidToSolid` patch) exchanges heat via `coupledTemperature` boundary conditions.

- **Fluid**: hisa density-based compressible solver, SST k-ω turbulence
- **Solid**: `thermalSolid` steady-state energy solver (sensibleInternalEnergy / eConst)
- **Coupling**: CHT via mapped wall patches; wall heat flux sampled every write interval

## Results

### Mach Contours (t = 1 s)

Oblique bow shock ahead of the cylinder. Subsonic stagnation region at the leading face, supersonic expansion around the shoulders.

![Mach contours](images/fluid_Mach_t1.png)

### Fluid Temperature (t = 1 s)

Peak temperature at stagnation point (~800 K). Thermal boundary layer trails downstream. Freestream at 293 K.

![Fluid temperature](images/fluid_T_t1.png)

### Wall Heat Flux on Solid Surface (t = 1 s)

Circumferential heat flux distribution on the `fluidToSolid` patch. Stagnation face (upstream): peak flux ~4.4 MW/m². Leeward face: flux approaches zero. Negative sign = heat flowing from fluid into solid.

![Wall heat flux](images/fluid_wallHeatFlux_t1.png)

### Solid Temperature (t = 1 s)

Cross-section at z = 0.5 m. Stagnation side (left) heated to ~770 K, leeward side ~630 K. Solid equilibrating toward recovery temperature of 739 K.

![Solid temperature](images/solid_T_t1.png)

### Wall Heat Flux Convergence

Mean and peak wall heat flux reach statistical steady state within the first ~0.1 s. Total heat rate into solid: ~234 kW at t = 1 s.

![Heat flux convergence](images/wallHeatFlux_convergence.png)

### Mesh (z = 0.5 midplane)

Unstructured snappyHexMesh around the cylinder body with boundary layer refinement.

![Mesh midplane](images/mesh_midplane.png)

## Key Results Summary

| Quantity | Value |
|---------|-------|
| Mean wall heat flux at t=1 s | 1.24 MW/m² |
| Peak wall heat flux (stagnation) | 4.37 MW/m² |
| Total heat rate into solid | 234 kW |
| Solid wall temp range | 628–769 K |
| Analytical recovery temperature | 739 K |
| Run time (4 cores, 10,000 steps) | ~44 min |

## Validation

No experiment-specific dataset is bundled with this case. Physical consistency checks:

- Wall temperature range (628–769 K) brackets the analytical recovery temperature (739 K) — correct: solid equilibrating from 293 K initial toward adiabatic wall temperature
- Heat flux magnitude and spatial distribution (large at leading edge, decaying downstream) consistent with Eckert reference temperature method for turbulent compressible flat plate / cylinder (Eckert 1955, AGARD AR-138)
- Bow shock angle matches theoretical oblique shock at Mach 2.9

## Workflow

```bash
# Mesh
./Allmesh

# Decompose (4 cores)
decomposePar -allRegions -force

# Run
mpirun -np 4 multiRegionSolver -parallel > log.multiRegionSolver 2>&1

# Reconstruct
reconstructPar -allRegions

# Post-process
pvbatch postprocess_images.py
/home/andrew/openfoam_jobs/.venv/bin/python plot_heatflux.py
```

## OF13 Porting Notes

See [`OF13_PORTING_NOTES.md`](OF13_PORTING_NOTES.md) for full documentation of all changes required to port from OpenFOAM 4.x to OpenFOAM 13, including hisa source-code modifications and recompilation steps.
