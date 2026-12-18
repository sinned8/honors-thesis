import pandas as pd
from pathlib import Path

root = Path(__file__).resolve().parents[1]

df = pd.read_csv(root /  "outputs" /"shu_WangCorr_runtime_trials.csv")

summary = df.groupby(["Method", "N"]).agg(
    Trials=("Runtime", "count"),
    PhysicalElements=("PhysicalElements", "first"),
    TotalElements=("TotalElements", "first"),
    Timesteps=("Timesteps", "first"),
    StepCounts=("Timesteps", "nunique"),
    MeanRuntime=("Runtime", "mean"),
    StdRuntime=("Runtime", "std"),
    MinRuntime=("Runtime", "min"),
    MaxRuntime=("Runtime", "max")
).reset_index()

summary["CV"] = (summary["StdRuntime"] / summary["MeanRuntime"]) * 100

# normalized runtime per physical element per timestep
summary["TimePerElementStep_ns"] = (summary["MeanRuntime"] /(summary["PhysicalElements"] * summary["Timesteps"])) * 1e9

print(summary.to_string(index=False))

summary.to_csv(
    root / "outputs" / "shu_WangCorr_runtime_summary.csv",
    index=False
)