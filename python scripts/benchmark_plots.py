import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

root = Path(__file__).resolve().parent.parent
output = root / "outputs" / "benchmark_plots"
output.mkdir(parents=True, exist_ok=True)

runtime = pd.read_csv(root / "outputs" / "shu_WangCorr_runtime_summary.csv")
errors = pd.read_csv(root / "outputs" / "preliminary" / "lagrangian_first_order" / "shu_osher" / "shu_wangcorr_errors.csv")

# method names are lowercase in the runtime csv and uppercase in the error csv
runtime["Method"] = runtime["Method"].str.upper()
errors["Method"] = errors["Method"].str.upper()

fvm = runtime[runtime["Method"] == "FVM"].sort_values("N")
sph = runtime[runtime["Method"] == "SPH"].sort_values("N")

methods = [(fvm, "FVM", "o"), (sph, "SPH", "s")]
resolutions = sorted(runtime["N"].unique())


# making a shared common format for plots
def finish_plot(title, xlabel, ylabel, filename, resolution_axis=True):
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    if resolution_axis:
        plt.xticks(resolutions, resolutions)
    plt.grid(True, which="major", alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(output / filename, dpi=300)



# plot 1a mean runtime vs resolution (FVM)


plt.figure(figsize=(10, 6))

plt.errorbar(
    fvm["N"],
    fvm["MeanRuntime"],
    yerr=fvm["StdRuntime"],
    marker="o",
    color="tab:blue",
    capsize=5,
    label="FVM"
)

finish_plot(
    "Shu-Osher Mean Runtime - FVM",
    "Nominal Resolution (N)",
    "Mean Runtime (s)",
    "shu_runtime_fvm.png"
)



# plot 1b mean runtime vs resolution (SPH)
plt.figure(figsize=(10, 6))

plt.errorbar(
    sph["N"],
    sph["MeanRuntime"],
    yerr=sph["StdRuntime"],
    marker="s",
    color="tab:orange",
    capsize=5,
    label="SPH"
)

finish_plot(
    "Shu-Osher Mean Runtime - SPH",
    "Nominal Resolution (N)",
    "Mean Runtime (s)",
    "shu_runtime_sph.png"
)
#plot 2 log log runtime scaling & fitted power laws
plt.figure(figsize=(8, 5))
for data, method, marker in methods:
    N = data["N"].to_numpy()
    T = data["MeanRuntime"].to_numpy()

    slope, intercept = np.polyfit(np.log(N), np.log(T), 1)
    fitted_runtime = np.exp(intercept) * N ** slope

    line, = plt.loglog(N, T, marker + "-", label=method)
    plt.loglog(N, fitted_runtime, "--", color=line.get_color(),label=f"{method} fit: p = {slope:.3f}")
    plt.gca().xaxis.set_minor_formatter(plt.NullFormatter())
    # print(f"{method} runtime scaling exponent: {slope:.4f}")

finish_plot("Shu–Osher Runtime Scaling", "Nominal Resolution (N)",
            "Mean Runtime (s)", "shu_runtime_scaling.png")

#plot 3 timesteps
plt.figure(figsize=(8, 5))
for data, method, marker in methods:
    plt.plot(data["N"], data["Timesteps"], marker + "-", label=method)

finish_plot("Shu–Osher Timestep Counts", "Nominal Resolution (N)",
            "Number of Timesteps", "shu_timesteps.png")

# plot 4 normalized runtime per physical element per timestep
plt.figure(figsize=(8, 5))
for data, method, marker in methods:
    plt.semilogy(data["N"], data["TimePerElementStep_ns"], marker + "-", label=method)

finish_plot("Shu–Osher Runtime per Element per Timestep",
            "Nominal Resolution (N)", "Runtime (ns / element / timestep)",
            "shu_runtime_per_element_step.png")

#plot 5 runtime ratio at same resolution, merged by N instead of
#assuming both array have same row order
ratio = pd.merge(fvm[["N", "MeanRuntime"]], sph[["N", "MeanRuntime"]],
                 on="N", suffixes=("_FVM", "_SPH"), validate="one_to_one")
ratio = ratio.sort_values("N")
ratio["RuntimeRatio"] = ratio["MeanRuntime_SPH"] / ratio["MeanRuntime_FVM"]

plt.figure(figsize=(8, 5))
plt.plot(ratio["N"], ratio["RuntimeRatio"], "o-", label="SPH / FVM")
plt.ylim(bottom=0)
plt.ylim(0, 650)
finish_plot("Shu–Osher Runtime Ratio", "Nominal Resolution (N)",
            "SPH Runtime / FVM Runtime", "shu_runtime_ratio.png")

#plot 6 accuracy vs runtime
comparison = pd.merge(runtime, errors, on=["Method", "N", "PhysicalElements"],
                      validate="one_to_one")
if len(comparison) != len(runtime):
    raise ValueError("Some runtime configurations have no matching error data")

plt.figure(figsize=(8, 5))
for _, method, marker in methods:
    data = comparison[comparison["Method"] == method].sort_values("N")
    plt.loglog(data["MeanRuntime"], data["L1"], marker + "-", label=method)


    for _, row in data.iterrows():
        plt.annotate(str(row["N"]), (row["MeanRuntime"], row["L1"]),
                     xytext=(5, 5), textcoords="offset points", fontsize=8)
plt.margins(x=0.10, y=0.10)
finish_plot("Shu–Osher Accuracy vs Runtime (Preliminary)",
            "Mean Runtime (s)", r"$L_1$ Density Error",
            "shu_accuracy_vs_runtime.png", resolution_axis=False)

plt.show()

