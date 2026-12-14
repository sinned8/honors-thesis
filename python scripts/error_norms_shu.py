import numpy as np
import pandas as pd
from scipy.io import loadmat
from pathlib import Path

def compute_error_norms(solution, reference, x, variable):

    solution = solution.sort_values("x")

    x_ref = reference["xv"].flatten()
    rho_ref = reference["r"].flatten()

    q = np.interp(x, solution["x"], solution[variable])
    q_ref = np.interp(x, x_ref, rho_ref)

    error = q - q_ref


    max_error_index = np.argmax(np.abs(error))
    print(f"Maximum error at x = {x[max_error_index]:.6f}")
    print(f"Numerical density = {q[max_error_index]:.6f}")
    print(f"Reference density = {q_ref[max_error_index]:.6f}")
    L1 = np.mean(np.abs(error))
    L2 = np.sqrt(np.mean(error**2))
    Linf = np.max(np.abs(error))

    return L1, L2, Linf


root = Path(__file__).resolve().parent.parent
reference = loadmat(root / "external" / "SHU_RHO_PROFILE_EXACT.mat")

resolutions = [200, 400, 800, 1600]

#common spatial interval for all resolutions
x = np.linspace(-4.975, 4.975, 20000)

for N in resolutions:

    solution = pd.read_csv(
        f"outputs/shu_SPH_SymGrad_N{N}.csv"
    )

    L1, L2, Linf = compute_error_norms(
        solution, reference, x, "Density"
    )

    print(f"N = {N}")
    print(f"L1 = {L1:.8e}")
    print(f"L2 = {L2:.8e}")
    print(f"Linf = {Linf:.8e}")
    print()