"""python3 benchmark_openmp.py [--energy old] [--repeats 3] — M=1000 для каждого запуска."""
import argparse
import csv
from statistics import median
from run_experiments import ROOT, new_folder, simulate


def benchmark(base, repeats, energy=None):
    """Сравнивает медианы времени для разных чисел потоков с однопоточным запуском."""
    folder = new_folder(f"openmp_{energy}" if energy else "openmp")
    params = {"energy_model": energy} if energy else {}
    baseline = None
    with (folder / "summary.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["threads", "M", "median_wall_s", "speedup", "efficiency_pct",
                         "trajectories_per_s", *[f"run_{i+1}_s" for i in range(repeats)]])
        for n in (1, 2, 4, 8, 16):
            times = [simulate(folder / f"threads_{n:02d}_run_{i+1}", base, n, M=1000, **params)
                     for i in range(repeats)]
            seconds = median(times)
            if baseline is None:
                baseline = seconds
            speedup = baseline / seconds
            efficiency = 100 * speedup / n
            writer.writerow([n, 1000, *[round(x, 6) for x in
                             (seconds, speedup, efficiency, 1000 / seconds, *times)]])
            out.flush()
            print(f"Потоки {n:2d}   {seconds:.3f} с   {speedup:.3f}×   "
                  f"{efficiency:.1f}%   {1000 / seconds:.2f} траекторий/с", flush=True)
    print(folder / "summary.csv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repeats", type=int, default=1, help="повторов для каждого числа потоков")
    parser.add_argument("--energy", choices=("old", "new"),
                        help="энергетическая модель для всех запусков серии")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats должен быть положительным")
    benchmark((ROOT / "config.txt").read_text(encoding="utf-8"), args.repeats, args.energy)
