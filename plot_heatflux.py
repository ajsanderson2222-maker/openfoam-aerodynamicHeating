"""
Plot wall heat flux convergence history from postProcessing data.
Also plots mean heat flux vs analytical Eckert estimate.
"""
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import os

DAT = "/home/andrew/openfoam_jobs/openfoam-aerodynamicHeating/postProcessing/fluid/wallHeatFlux/0/wallHeatFlux.dat"
IMG_DIR = "/home/andrew/openfoam_jobs/openfoam-aerodynamicHeating/images"

# --- load data ---
data = np.genfromtxt(DAT, skip_header=2,
                     dtype=float,
                     usecols=(0, 2, 3, 4, 5))
# cols: time, min, max, Q_total, q_mean
t      = data[:, 0]
q_min  = data[:, 1]   # most negative = peak heat flux (leading edge)
q_max  = data[:, 2]   # least negative
Q_tot  = data[:, 3]   # total W
q_mean = data[:, 4]   # area-weighted mean W/m²

# --- analytical recovery temperature (Mach 2.91) ---
T_inf = 293.0
U_inf = 1000.0
gamma = 1.4
R     = 287.0
Cp    = 1004.7
Pr    = 0.72
M_inf = U_inf / np.sqrt(gamma * R * T_inf)
r     = Pr ** (1.0/3.0)   # turbulent recovery factor
T_r   = T_inf * (1.0 + r * (gamma-1)/2.0 * M_inf**2)

fig, axes = plt.subplots(2, 2, figsize=(12, 8))
fig.suptitle(f"aerodynamicHeating CHT — Mach {M_inf:.2f}, $p_\\infty$=100 kPa, $T_\\infty$=293 K",
             fontsize=13)

# --- subplot 1: mean & min heat flux vs time ---
ax = axes[0, 0]
ax.plot(t, np.abs(q_mean)*1e-6, label="|q̄| mean", color="steelblue")
ax.plot(t, np.abs(q_min)*1e-6,  label="|q| peak (leading edge)", color="tomato", linestyle="--")
ax.set_xlabel("Time [s]")
ax.set_ylabel("|q| [MW/m²]")
ax.set_title("Wall Heat Flux Convergence")
ax.legend()
ax.grid(True, alpha=0.4)

# --- subplot 2: total heat rate ---
ax2 = axes[0, 1]
ax2.plot(t, np.abs(Q_tot)*1e-3, color="darkorange")
ax2.set_xlabel("Time [s]")
ax2.set_ylabel("|Q| [kW]")
ax2.set_title("Total Heat Rate into Solid")
ax2.grid(True, alpha=0.4)

# --- subplot 3: max heat flux (trailing region) ---
ax3 = axes[1, 0]
ax3.plot(t, np.abs(q_max), color="mediumseagreen")
ax3.set_xlabel("Time [s]")
ax3.set_ylabel("|q_min| [W/m²]")
ax3.set_title("Minimum Heat Flux Magnitude (trailing / thick BL)")
ax3.grid(True, alpha=0.4)

# --- subplot 4: annotation table ---
ax4 = axes[1, 1]
ax4.axis("off")
info = [
    ["Parameter", "Value"],
    ["Mach number", f"{M_inf:.2f}"],
    ["$T_\\infty$", f"{T_inf} K"],
    ["$p_\\infty$", "100 kPa"],
    ["$U_\\infty$", f"{U_inf} m/s"],
    ["Recovery temp ($T_r$)", f"{T_r:.0f} K"],
    ["Recovery factor $r$", f"{r:.3f}"],
    ["|q̄| at t=1 s", f"{abs(q_mean[-1])*1e-6:.2f} MW/m²"],
    ["|Q| at t=1 s", f"{abs(Q_tot[-1])*1e-3:.1f} kW"],
    ["Peak |q| at t=1 s", f"{abs(q_min[-1])*1e-6:.2f} MW/m²"],
]
table = ax4.table(cellText=info[1:], colLabels=info[0],
                  loc="center", cellLoc="left")
table.auto_set_font_size(False)
table.set_fontsize(10)
table.scale(1.2, 1.6)
ax4.set_title("Flow Conditions & Key Results")

plt.tight_layout()
out = os.path.join(IMG_DIR, "wallHeatFlux_convergence.png")
plt.savefig(out, dpi=150, bbox_inches="tight")
print(f"Saved {out}")
print(f"Recovery temperature (analytical) = {T_r:.1f} K")
print(f"Mach = {M_inf:.3f}")
