import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

root = Path(__file__).resolve().parent.parent
output = root / "outputs" / "benchmark_plots"
output.mkdir(parents=True, exist_ok=True)

work = pd.read_csv(root / "outputs" / "shu_work_counts.csv")
work["Method"] = work["Method"].str.upper()

fvm = work[work["Method"] == "FVM"].sort_values("N")
sph = work[work["Method"] == "SPH"].sort_values("N")

methods = [(fvm, "FVM", "o"), (sph, "SPH", "s")]
resolutions = sorted(work["N"].unique())


# same format as the runtime plots
def finish_plot(title, xlabel, ylabel, filename):
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.xticks(resolutions, resolutions)
    plt.grid(True, which="major", alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig(output / filename, dpi=300)


# plot 1 log log flux evaluations & fitted power laws
plt.figure(figsize=(8, 5))

for data, method, marker in methods:
    N = data["N"].to_numpy()
    fluxes = data["RusanovFluxEvaluations"].to_numpy()

    slope, intercept = np.polyfit(np.log(N), np.log(fluxes), 1)
    fitted_fluxes = np.exp(intercept) * N ** slope

    line, = plt.loglog(N, fluxes, marker + "-", label=method)
    plt.loglog(N, fitted_fluxes, "--", color=line.get_color(),
               label=f"{method} fit: p = {slope:.3f}")

plt.gca().xaxis.set_minor_formatter(plt.NullFormatter())

finish_plot("Shu–Osher Rusanov Flux Evaluations",
            "Nominal Resolution (N)", "Number of Flux Evaluations",
            "shu_flux_evaluations.png")


# plot 2 flux evaluations per physical element per timestep
plt.figure(figsize=(8, 5))

for data, method, marker in methods:
    fluxes_per_update = data["RusanovFluxEvaluations"] / data["PhysicalElementUpdates"]
    plt.plot(data["N"], fluxes_per_update, marker + "-", label=method)

plt.ylim(bottom=0)

finish_plot("Shu–Osher Flux Evaluations per Element per Timestep",
            "Nominal Resolution (N)", "Flux Evaluations / Element / Timestep",
            "shu_flux_per_element_step.png")


# plot 3 normalized SPH interaction counts
# physical element updates = physical particles * timesteps
plt.figure(figsize=(8, 5))

updates = sph["PhysicalElementUpdates"]

plt.plot(sph["N"], sph["ConservedCandidateCount"] / updates,
         "o-", label="Conserved candidates")

plt.plot(sph["N"], sph["RusanovFluxEvaluations"] / updates,
         "s-", label="Rusanov flux evaluations")

plt.plot(sph["N"], sph["VolumeInteractionCount"] / updates,
         "^-", label="Volume interactions")

plt.plot(sph["N"], sph["KernelMomentCount"] / updates,
         "x--", label="Kernel moments")

plt.plot(sph["N"], sph["VirtualMomentCount"] / updates,
         "d-", label="Virtual moments")

plt.ylim(bottom=0)

finish_plot("Shu–Osher Normalized SPH Interaction Counts",
            "Nominal Resolution (N)", "Count / Physical Particle / Timestep",
            "shu_sph_interactions_per_element_step.png")

plt.show()
