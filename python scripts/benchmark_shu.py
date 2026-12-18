import subprocess
import re
import csv
import math
from pathlib import Path


root = Path(__file__).resolve().parents[1]
exe = root / "cmake-build-release" / "Code.exe"

methods = ["fvm", "sph"]
resolutions = [200,400,800,1600,3200]
trials = 10


def run_benchmark(method, N):

    result = subprocess.run(
        [str(exe), method, str(N)],
        capture_output=True,
        text=True,
        cwd=root
    )

    output = result.stdout

    if result.returncode != 0:
        raise RuntimeError(output + result.stderr)


    runtime = float(re.search(r"Runtime = (\S+) seconds", output).group(1))
    steps = int(re.search(r"Timesteps = (\d+)", output).group(1))
    final_time = float(re.search(r"Final time = (\S+)", output).group(1))

    # makin sure the solver actually finished
    if not math.isclose(final_time, 1.8, rel_tol=0,
                        abs_tol=1e-12):
        raise RuntimeError("Simulation ended prematurely")
    if not math.isfinite(runtime) or runtime <= 0:
        raise RuntimeError("Invalid runtime")
    if "Warning:" in output:
        raise RuntimeError(output)

    # actual element counts
    if method == "fvm":
        physical = N
        total = int(re.search(r"Total cells = (\d+)", output).group(1))

    else:
        physical = int(re.search(r"Physical particles = (\d+)", output).group(1))
        total = int(re.search(r"Total particles = (\d+)", output).group(1))

    return physical, total, steps, runtime

# x prevents accidental overwriting
with open(root /  "outputs" /"shu_WangCorr_runtime_trials.csv", "x",newline="") as file:

    writer = csv.writer(file)

    writer.writerow([
        "Method", "N", "PhysicalElements",
        "TotalElements", "Trial", "Timesteps",
        "Runtime"
    ])

    for method in methods:
        for N in resolutions:

            # warm up run
            print(f"Warming up {method}, N = {N}")
            run_benchmark(method, N)

            # actual measured runs
            for trial in range(1, trials + 1):

                physical, total, steps, runtime = \
                    run_benchmark(method, N)

                writer.writerow([method, N, physical, total,
                    trial, steps, runtime
                ])

                file.flush()
                print(f"{method}, N = {N}, " f"Trial {trial}: {runtime:.6f}s")