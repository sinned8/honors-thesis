import csv
import subprocess
from pathlib import Path


root = Path(__file__).resolve().parent.parent
exe = root / "cmake-build-release-work" / "Code.exe"
output_file = root / "outputs" / "shu_work_counts.csv"

resolutions = [200, 400, 800, 1600, 3200]
methods = ["fvm", "sph"]

# Each count in the C output is separated by a comma or newline.
def get_values(output):
    values = {}
    for line in output.replace(",", "\n").splitlines():
        if "=" in line:
            name, value = line.split("=", 1)
            values[name.strip()] = value.strip()
    return values


if not exe.is_file():
    raise FileNotFoundError(f"Build Release-Work first: {exe}")


# "x" so we dont accidentally overwrite previous results
with open(output_file, "x", newline="") as file:
    writer = csv.writer(file)
    writer.writerow([
        "Method", "N", "PhysicalElements", "TotalElements",
        "Timesteps", "FinalTime", "PhysicalElementUpdates",
        "RusanovFluxEvaluations", "ConservedCandidateCount",
        "VolumeInteractionCount", "KernelMomentCount", "VirtualMomentCount"
    ])

    for method in methods:
        for N in resolutions:
            print(f"Running {method} N={N}...", flush=True)
            result = subprocess.run(
                [str(exe), method, str(N)], cwd=root, capture_output=True, text=True
            )

            if result.returncode != 0:
                raise RuntimeError(result.stdout + result.stderr)

            values = get_values(result.stdout)
            steps = int(values["Timesteps"])
            final_time = float(values["Final time"])

            if steps <= 0 or not abs(final_time - 1.8) < 1e-12:
                raise RuntimeError("Simulation did not reach t = 1.8")

            if method == "fvm":
                physical = int(values["N"])
                total = int(values["Total cells"])
                if physical != N:
                    raise RuntimeError("Unexpected FVM cell count")
                # First-order FVM: N+1 fluxes per timestep
                fluxes = (physical + 1) * steps
                candidates = ""
                volume = ""
                kernel = ""
                virtual = ""

            else:
                physical = int(values["Physical particles"])
                total = int(values["Total particles"])

                if "Rusanov flux evaluations" not in values:
                    raise RuntimeError("Build Release-Work with COUNT_WORK=ON")

                fluxes = int(values["Rusanov flux evaluations"])
                candidates = int(values["Conserved candidate count"])
                volume = int(values["Volume interaction count"])
                kernel = int(values["Kernel moment count"])
                virtual = int(values["Virtual moment count"])

                if fluxes <= 0 or fluxes > candidates:
                    raise RuntimeError("Invalid SPH interaction counts")

            if physical < N or total <= physical:
                raise RuntimeError("Invalid element counts")

            updates = physical * steps

            writer.writerow([
                method.upper(), N, physical, total, steps, final_time,
                updates, fluxes, candidates, volume, kernel, virtual
            ])
            file.flush()

            print(f"Timesteps: {steps}, Rusanov flux evaluations: {fluxes}")

print(f"Saved to {output_file}")