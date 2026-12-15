import pandas as pd
import matplotlib.pyplot as plt
from scipy.io import loadmat
from pathlib import Path

root = Path(__file__).resolve().parent.parent

reference = loadmat(
    root / "external" / "SHU_RHO_PROFILE_EXACT.mat"
)

x_ref = reference["xv"].flatten()
rho_ref = reference["r"].flatten()

resolutions = [800, 1600, 3200]
T_FINAL = 1.8

for N in resolutions:

    fvm = pd.read_csv(
        root / "outputs"/"preliminary"/"eulerian_first_order"/"shu_osher" / f"shu_N{N}.csv"
    )

    sph = pd.read_csv(
        root / "outputs" / f"shu_SPH_SymGrad_N{N}.csv"
    )

    fvm = fvm.sort_values("x")
    sph = sph.sort_values("x")

    plt.figure(figsize=(11, 5))

    plt.plot(
        fvm["x"], fvm["Density"],
        color="tab:blue",
        linewidth=1.3,
        label="First-Order FVM"
    )

    plt.plot(
        sph["x"], sph["Density"],
        color="tab:orange",
        linewidth=1.3,
        label="First-Order SPH"
    )

    plt.plot(
        x_ref, rho_ref,
        color="black",
        linestyle="--",
        linewidth=1.0,
        label="WENO5 Reference (N = 4000)"
    )

    plt.xlabel("x")
    plt.ylabel("Density")

    plt.title(
        f"Shu–Osher Density Comparison — N = {N}, t = {T_FINAL}"
    )

    plt.xlim(-5, 5)
    plt.ylim(0.7, 4.9)

    plt.grid(alpha=0.25)
    plt.legend(loc="lower left")
    plt.tight_layout()

    # save full comparison
    plt.savefig(
        root / "outputs" / f"shu_comparison_N{N}.png",
        dpi=300
    )

    # zoom into the shock interaction region
    plt.xlim(0.5, 2.7)

    plt.title(
        f"Shu–Osher Density Comparison (Zoomed) — N = {N}"
    )

    # plt.savefig(
    #     root / "outputs" / f"shu_comparison_zoom_N{N}.png",
    #     dpi=300
    # )

    plt.show()
    plt.close()