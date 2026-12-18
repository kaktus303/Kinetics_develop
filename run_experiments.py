"""python3 run_experiments.py [experiments.csv] — одна строка на запуск."""
import argparse
import csv
import math
import os
from pathlib import Path
import re
import subprocess
import time
from datetime import datetime

ROOT = Path(__file__).resolve().parent
PROGRAM = ROOT / "rna_simulator"
FIELDS = ["Teta", "temperature", "main_sequence", "M", "threads"]


def new_folder(label):
    """Создаёт каталог с меткой времени, чтобы сохранить предыдущие серии."""
    folder = ROOT / "results" / f"{label}_{datetime.now():%Y%m%d_%H%M%S_%f}"
    folder.mkdir(parents=True)
    print(folder, flush=True)
    return folder


def simulate(folder, base, threads, **params):
    """Запускает симулятор с отдельным конфигом и проверяет количество траекторий."""
    # Заменяем все вхождения ключа, даже если он повторяется в исходном конфиге.
    for key, value in params.items():
        pattern = rf"^[ \t]*{key}[ \t]*[=:].*$"
        line = f"{key} = {value}"
        base, count = re.subn(pattern, line, base, flags=re.MULTILINE)
        if not count:
            base += "\n" + line + "\n"

    folder.mkdir()
    (folder / "config.txt").write_text(base, encoding="utf-8")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE",
               OMP_THREAD_LIMIT=str(threads))
    print(f"{folder.name}   M={params['M']}   потоков={threads}", flush=True)
    log = folder / "console.log"
    with log.open("wb") as stream:
        start = time.perf_counter()
        result = subprocess.run([PROGRAM], cwd=folder, env=env,
                                stdout=stream, stderr=subprocess.STDOUT)
        elapsed = time.perf_counter() - start
    if result.returncode:
        raise SystemExit(f"Код завершения {result.returncode}. См. {log}")
    completed = len((folder / "rib_passed.txt").read_text().split())
    if completed != int(params["M"]):
        raise SystemExit(f"В {folder} записано {completed} из {params['M']} траекторий")
    print(f"Готово за {elapsed:.3f} с", flush=True)
    return elapsed


def read_plan(path):
    """Проверяет все строки CSV до начала первого эксперимента."""
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.reader(stream, skipinitialspace=True)
        if next(reader, []) != FIELDS:
            raise SystemExit("Ожидается заголовок " + ",".join(FIELDS))
        jobs = []
        for row in reader:
            if not row:
                continue
            try:
                duration, temp, seq, runs, threads = (s.strip() for s in row)
                duration, temp = float(duration), float(temp)
                runs, threads = int(runs), int(threads)
                if not (0 < duration < math.inf and -273.15 < temp < math.inf
                        and 0 < runs <= 2147483647 and 0 < threads <= 2147483647
                        and re.fullmatch("[ACGUacgu]+", seq)):
                    raise ValueError
            except ValueError:
                raise SystemExit(f"Проверь строку {reader.line_num} в {path}. "
                                 "Нужны время > 0, температура в °C, РНК из ACGU, "
                                 "целые положительные M и threads.") from None
            jobs.append(dict(zip(FIELDS, (duration, temp, seq.upper(), runs, threads))))
    if not jobs:
        raise SystemExit("В плане нет запусков")
    return jobs


def main():
    """Выполняет план последовательно и сохраняет сводку после каждого запуска."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", nargs="?", type=Path, default=ROOT / "experiments.csv")
    jobs = read_plan(parser.parse_args().plan)
    base = (ROOT / "config.txt").read_text(encoding="utf-8")
    folder = new_folder("series")
    with (folder / "summary.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["folder", *FIELDS, "wall_s"])
        for i, job in enumerate(jobs, 1):
            name = f"{i:03d}_{job['temperature']:g}C_{job['threads']}threads"
            seconds = simulate(folder / name, base, **job)
            writer.writerow([name, *[job[k] for k in FIELDS], round(seconds, 6)])
            out.flush()


if __name__ == "__main__":
    main()
