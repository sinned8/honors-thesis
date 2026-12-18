import sys
import numpy as np
import pandas as pd
from pathlib import Path
from sod_exact import exact_sod_solution


def compute_error_norms(solution, x, t):

    solution = solution.sort_values("x")

    # make sure solution covers evaluation interval
    if x[0] < solution["x"].min() - 1e-12 or \
            x[-1] > solution["x"].max() + 1e-12:
        raise ValueError("Solution does not cover evaluation interval")

    # interpolate numerical density onto common points
    rho_num = np.interp(
        x, solution["x"], solution["Density"]
    )

    # calculate exact density at common points
    rho_exact, _, _ = exact_sod_solution(
        x, t, x0=0.5, gamma=1.4
    )

    error = rho_num - rho_exact

    L1 = np.mean(np.abs(error))
    L2 = np.sqrt(np.mean(error**2))
    Linf = np.max(np.abs(error))

    return L1, L2, Linf


if __name__ == "__main__":

    # csv_file = sys.argv[1]
    # solution = pd.read_csv(csv_file)

    t = 0.2

    # # common spatial interval for all methods
    # x_eval = np.linspace(0.005, 0.995, 20000)
    #
    # L1, L2, Linf = compute_error_norms(
    #     solution, x_eval, t
    # )
    #
    # print(f"\nFile = {Path(csv_file).name}")
    # print(f"Data points = {len(solution)}")
    # print(f"L1 = {L1:.8e}")
    # print(f"L2 = {L2:.8e}")
    # print(f"Linf = {Linf:.8e}")
    resolutions = [200, 400, 800, 1600, 3200]

    root = Path(__file__).resolve().parent.parent
    for N in resolutions:


        solution = pd.read_csv(
            root / "outputs" / f"sod_SPH_WangCorr_N{N}.csv"
        )
        # common spatial interval for all methods
        x_eval = np.linspace(0.005, 0.995, 20000)

        L1, L2, Linf = compute_error_norms(
            solution, x_eval,t
        )

        print(f"\nFile = sod_SPH_WangCorr_N{N}.csv")
        print(f"Data points = {len(solution)}")
        print(f"L1 = {L1:.8e}")
        print(f"L2 = {L2:.8e}")
        print(f"Linf = {Linf:.8e}")