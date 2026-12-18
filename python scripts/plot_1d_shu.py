import pandas as pd
import sys
import matplotlib.pyplot as plt
import numpy as np
from scipy.io import loadmat
from pathlib import Path






csv_file = sys.argv[1]
N = sys.argv[2]
T_FINAL = sys.argv[3]


df = pd.read_csv(csv_file)

x = df["x"]
rho = df["Density"]
velocity = df["Velocity"]
pressure = df["Pressure"]

root = Path(__file__).resolve().parent.parent
reference = loadmat(root / "external" / "SHU_RHO_PROFILE_EXACT.mat")



#debugging plot
fig, axes = plt.subplots(
    3, 1,
    figsize=(11, 8),
    sharex=True
)

# axes[0].plot(x, rho, linewidth=1.2 , label="WENO3 + SSP-RK2 + Rusanov")
# axes[0].set_ylabel("Density")
# axes[0].grid(alpha=0.25)
# axes[0].legend(loc="upper right")

axes[0].plot(x, rho, linewidth=1.2 , label="SPH + FWD Euler + Rusanov + WangCorr")
# axes[0].plot(x, rho, linewidth=1.2 , label="First-Order FVM (Rusanov + FWD Euler)")
axes[0].set_ylabel("Density")
axes[0].grid(alpha=0.25)
axes[0].legend(loc="lower left")

axes[1].plot(x, velocity, linewidth=1.2)
axes[1].set_ylabel("Velocity")
axes[1].grid(alpha=0.25)

axes[2].plot(x, pressure, linewidth=1.2)
axes[2].set_ylabel("Pressure")
axes[2].set_xlabel("x")
axes[2].grid(alpha=0.25)

axes[2].set_xlim(-5, 5)

fig.suptitle(f"Shu–Osher Problem — N = {N}, t = {T_FINAL}")
plt.tight_layout()

plt.savefig(
    root / "outputs"/"preliminary"/"lagrangian_first_order"/"shu_osher" / f"shu_SPH_WangCorr_N{N}",
    dpi=300)
plt.show()



plt.figure(figsize=(10, 4.5))

# plt.plot(
#     x,
#     rho,
#     linewidth=1.3,
#     label="WENO3 + SSP-RK2 + Rusanov"
# )

plt.plot(
    x,
    rho,
    linewidth=1.3,
    label="SPH + FWD Euler + Rusanov + WangCorr"
    # label="First-Order FVM (Rusanov + FWD Euler)"
)

plt.xlabel("x")
plt.ylabel("Density")
plt.title(f"Shu–Osher Density — N = {N}, t = {T_FINAL}")
plt.xlim(-5, 5)

x_ref = reference["xv"].flatten()
rho_ref = reference["r"].flatten()

plt.plot(
    x_ref,
    rho_ref,
    color="black",
    linestyle="--",
    linewidth=1.0,
    label="WENO5 Reference"
)

plt.grid(alpha=0.25)
plt.legend()

plt.tight_layout()

plt.savefig(
    root / "outputs"/"preliminary"/"lagrangian_first_order"/"shu_osher" / f"shu_SPH_WangCorr_density_N{N}",
    dpi=300)
plt.show()






