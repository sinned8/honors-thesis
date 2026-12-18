import csv
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parent.parent
exe = root / "cmake-build-release" / "Code.exe"
output_file = root / "outputs" /"shu_memory.csv"

resolutions = [200, 400, 800, 1600, 3200]
methods = ["fvm", "sph"]


def get_values(output):
    values = {}

    for line in output.replace(",", "\n").splitlines():
        if "=" in line:
            name, value = line.split("=", 1)
            values[name.strip()] = value.strip()

    return values

#basic memory info plotting
with open(output_file, "x", newline="") as file:
    writer = csv.writer(file)

    writer.writerow([
        "Method",
        "N",
        "PhysicalElements",
        "TotalElements",
        "Timesteps",
        "SolverHeapBytes",
        "PeakWorkingSetBytes"
    ])

    for method in methods:
        for N in resolutions:

            print(f"Running {method} N={N}...", flush=True)

            result = subprocess.run(
                [str(exe), method, str(N)],
                cwd=root,
                capture_output=True,
                text=True
            )

            if result.returncode != 0:
                raise RuntimeError(result.stdout + result.stderr)

            values = get_values(result.stdout)

            steps = int(values["Timesteps"])
            final_time = float(values["Final time"])

            if steps <= 0 or abs(final_time - 1.8) >= 1e-12:
                raise RuntimeError("Simulation did not complete")

            if method == "fvm":
                physical = int(values["N"])
                total = int(values["Total cells"])

                expected_memory = 96 * physical + 360

            else:
                physical = int(values["Physical particles"])
                total = int(values["Total particles"])

                expected_memory = 88 * physical + 704

            heap_memory = int(
                values["Solver heap memory"].split()[0]
            )

            peak_memory = int(
                values["Peak working set"].split()[0]
            )

            if heap_memory != expected_memory:
                raise RuntimeError("Unexpected heap allocation")

            writer.writerow([
                method.upper(),
                N,
                physical,
                total,
                steps,
                heap_memory,
                peak_memory
            ])

            file.flush()

            print(f"Solver heap: {heap_memory} bytes")
            print(f"Peak working set: {peak_memory} bytes")

print(f"Saved to {output_file}")