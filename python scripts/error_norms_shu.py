import sys
import numpy as np
import pandas as pd
from scipy.io import loadmat
from pathlib import Path


def compute_error_norms(solution, reference, x, variable):

    solution = solution.sort_values("x")

    x_ref = reference["xv"].flatten()
    rho_ref = reference["r"].flatten()

    # make sure reference coordinates are sorted
    order = np.argsort(x_ref)
    x_ref = x_ref[order]
    rho_ref = rho_ref[order]

    # make sure solution covers evaluation interval
    if x[0] < solution["x"].min() - 1e-12 or \
            x[-1] > solution["x"].max() + 1e-12:
        raise ValueError("Solution does not cover evaluation interval")

    if x[0] < x_ref[0] or x[-1] > x_ref[-1]:
        raise ValueError("Reference does not cover evaluation interval")

    q = np.interp(x, solution["x"], solution[variable])
    q_ref = np.interp(x, x_ref, rho_ref)

    error = q - q_ref

    L1 = np.mean(np.abs(error))
    L2 = np.sqrt(np.mean(error**2))
    Linf = np.max(np.abs(error))

    return L1, L2, Linf


if __name__ == "__main__":

    root = Path(__file__).resolve().parent.parent

    reference = loadmat(
        root / "external" / "SHU_RHO_PROFILE_EXACT.mat"
    )


    # csv_file = sys.argv[1]
    # solution = pd.read_csv(csv_file)

    # # common spatial interval for all methods
    # x_eval = np.linspace(-4.95, 4.95, 20000)
    #
    # L1, L2, Linf = compute_error_norms(
    #     solution, reference, x_eval, "Density"
    # )
    #
    # print(f"\nFile = {Path(csv_file).name}")
    # print(f"Data points = {len(solution)}")
    # print(f"L1 = {L1:.8e}")
    # print(f"L2 = {L2:.8e}")
    # print(f"Linf = {Linf:.8e}")

    resolutions = [200, 400, 800, 1600, 3200]

    for N in resolutions:


        solution = pd.read_csv(
            root / "outputs" / f"shu_SPH_WangCorr_N{N}.csv"
        )
            # common spatial interval for all methods
        x_eval = np.linspace(-4.95, 4.95, 20000)

        L1, L2, Linf = compute_error_norms(
            solution, reference, x_eval, "Density"
        )

        print(f"\nFile = shu_SPH_WangCorr_N{N}.csv")
        print(f"Data points = {len(solution)}")
        print(f"L1 = {L1:.8e}")
        print(f"L2 = {L2:.8e}")
        print(f"Linf = {Linf:.8e}")