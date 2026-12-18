import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path

root = Path(__file__).resolve().parent.parent
output = root / "outputs" / "benchmark_plots"
output.mkdir(parents=True, exist_ok=True)

memory_file = root / "outputs" / "shu_memory.csv"


memory = pd.read_csv(memory_file)
errors = pd.read_csv(root / "outputs" / "preliminary" /
                     "lagrangian_first_order" / "shu_osher" /
                     "shu_wangcorr_errors.csv")

memory["Method"] = memory["Method"].str.upper()
errors["Method"] = errors["Method"].str.upper()

# convert bytes to KiB and normalize by actual physical elements
memory["SolverHeapKiB"] = memory["SolverHeapBytes"] / 1024
memory["BytesPerElement"] = (memory["SolverHeapBytes"] / memory["PhysicalElements"])

fvm = memory[memory["Method"] == "FVM"].sort_values("N")
sph = memory[memory["Method"] == "SPH"].sort_values("N")

methods = [(fvm, "FVM", "o", "tab:blue"),(sph, "SPH", "s", "tab:orange")]
resolutions = sorted(memory["N"].unique())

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

# plot 1 solver heap memory vs nominal resolution
plt.figure(figsize=(8, 5))

for data, method, marker, color in methods:
    plt.plot(data["N"], data["SolverHeapKiB"], marker + "-", color=color, label=method)

plt.ylim(bottom=0)

finish_plot("Shu–Osher Solver Heap Memory","Nominal Resolution (N)",
            "Solver Heap Memory (KiB)","shu_solver_heap_memory.png")

# plot 2 normalized heap memory per physical computational element
plt.figure(figsize=(8, 5))

for data, method, marker, color in methods:
    plt.plot(data["N"], data["BytesPerElement"], marker + "-", color=color, label=method)

plt.ylim(0, 110)

finish_plot("Shu–Osher Memory per Physical Element","Nominal Resolution (N)",
            "Solver Heap Memory (Bytes / Physical Element)","shu_memory_per_element.png")

# plot 3 accuracy vs memory
# match method, nominal resolution, and physical element counts
comparison = pd.merge(memory, errors, on=["Method", "N", "PhysicalElements"],
                      validate="one_to_one")

if len(comparison) != len(memory):
    raise ValueError("Some memory configurations have no matching error data")

plt.figure(figsize=(8, 5))

for _, method, marker, color in methods:
    data = comparison[comparison["Method"] == method].sort_values("N")

    plt.loglog(data["SolverHeapKiB"], data["L1"], marker + "-", color=color, label=method)

    # keep labels from the two methods separated
    for _, row in data.iterrows():
        if method == "FVM" and row["N"] <= 800:
            offset, alignment = (-5, -12), "right"
        else:
            offset, alignment = (5, 5), "left"
        plt.annotate(str(row["N"]),(row["SolverHeapKiB"], row["L1"]), xytext=offset, textcoords="offset points",
                     ha=alignment, fontsize=8)


plt.xticks([20, 40, 80, 160, 320], ["20", "40", "80", "160", "320"])
plt.yticks([0.05, 0.075, 0.10, 0.15], ["0.05", "0.075", "0.10", "0.15"])
plt.gca().xaxis.set_minor_formatter(plt.NullFormatter())
plt.gca().yaxis.set_minor_formatter(plt.NullFormatter())
plt.margins(x=0.12, y=0.10)

finish_plot("Shu–Osher Accuracy vs Memory (Preliminary)",
            "Solver Heap Memory (KiB)", r"$L_1$ Density Error",
            "shu_accuracy_vs_memory.png", resolution_axis=False)

plt.show()