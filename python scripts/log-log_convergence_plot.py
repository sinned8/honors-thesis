import pandas as pd
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.ticker import FormatStrFormatter

root = Path(__file__).resolve().parent.parent

df = pd.read_csv(
    root / "outputs"/"preliminary"/"summary_results"/"sod_baseline_errors.csv"
)

fvm = df[df["Method"] == "FVM"]
sph = df[df["Method"] == "SPH"]

plt.loglog(fvm["N"], fvm["L1"], "o-", label="First-Order FVM")
plt.loglog(sph["N"], sph["L1"], "s-", label="First-Order SPH")

resolutions = [100, 200, 400, 800, 1600, 3200]

plt.xticks(resolutions, resolutions)

plt.xlabel("Nominal Resolution (N)")
plt.ylabel(r"$L_1$ Density Error")
plt.title("Sod Density Convergence (t = 1.8)")
# plt.yticks([0.08,0.10,0.12,0.14,0.16,0.18,0.20])
# plt.gca().yaxis.set_major_formatter(FormatStrFormatter("%.2f"))

# plt.yticks([0.15, 0.175, 0.20, 0.225, 0.25,0.275, 0.30, 0.325, 0.35])
# plt.gca().yaxis.set_major_formatter(FormatStrFormatter("%.3f"))

# plt.yticks([0.6, 0.8, 1.0, 1.2, 1.4, 1.6,1.8, 2.0, 2.4, 2.8])
# plt.gca().yaxis.set_major_formatter(FormatStrFormatter("%.1f"))

plt.yticks([0.003, 0.004, 0.005, 0.006, 0.008,0.010, 0.012, 0.016, 0.020, 0.025])
plt.gca().yaxis.set_major_formatter(FormatStrFormatter("%.3f"))

plt.grid(True, which="both", alpha=0.25)
plt.legend()
plt.tight_layout()
plt.savefig(
    root / "outputs" / "preliminary" / "summary_results"
    / "sod_baseline_L1_convergence.png",
    dpi=300,
    bbox_inches="tight"
)

plt.show()