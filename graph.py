"""Строит графики по выходным файлам симулятора."""

import sys
import argparse
import matplotlib.pyplot as plt
import re
import numpy as np

def parse_args():
    """Разбирает параметры выбора структуры, графика и сглаживания."""
    parser = argparse.ArgumentParser(
        description="Анализ результатов симуляции РНК")
    parser.add_argument("k", type=int, nargs='?', default=0,
                        help="Номер фолдинга или спирали (K), по умолчанию 0")
    parser.add_argument("--hel", action="store_true", 
                        help="Использовать файл heliset_result.txt и искать 'Helix № k'")
    parser.add_argument("--end", action="store_true", 
                        help="Отобразить вертикальную линию завершения формирования последовательности")
    parser.add_argument("--ter", action="store_true", 
                        help="Отобразить теоретическую кривую L(1 - e^(kt))")
    parser.add_argument("--metr", action="store_true", 
                        help="Добавить на график значения Metric из run_info.txt")
    parser.add_argument("-hist", action="store_true", 
                        help="Отобразить гистограмму Pairs hist из run_info.txt")
    
    parser.add_argument("--ribo_hist", type=int, choices=[0, 1, 2],
                        help="Отобразить гистограмму из ribo_hist_interval_N (0, 1 или 2)")
    
    parser.add_argument("--growhist", type=int, choices=[0, 1, 2, 3],
                        help="Отобразить гистограмму из poly_hist_interval_N (0, 1, 2 или 3)")
    
    parser.add_argument("--log", action="store_true", 
                        help="Использовать логарифмическую шкалу для оси Y")
    parser.add_argument("--rib", action="store_true", 
                        help="Отобразить движение рибосомы (ось X от 0 до Teta, Y + 30)")
    
    # ФЛАГ ДЛЯ СКОРОСТИ
    parser.add_argument("--speed", action="store_true",
                        help="Отобразить скорость движения рибосомы (используется вместе с --rib)")
    
    # НОВЫЙ ФЛАГ ДЛЯ СГЛАЖИВАНИЯ СКОРОСТИ
    parser.add_argument("--smooth", type=int, default=15,
                        help="Ширина окна сглаживания для графика скорости (по умолчанию 15). 1 — без сглаживания.")
    
    parser.add_argument("--size", action="store_true", 
                        help="Отобразить данные Size (ось X от 0 до Teta)")
    parser.add_argument("--dist", action="store_true", 
                        help="Отобразить данные Dist (ось X от 0 до Teta)")
    
    # НОВЫЙ ФЛАГ ДЛЯ ГИСТОГРАММЫ ПРОХОЖДЕНИЯ РИБОСОМЫ
    parser.add_argument("--ribpassed", action="store_true",
                        help="Отобразить гистограмму времени прохождения из файла rib_passed.txt")
    return parser.parse_args()

def get_run_info():
    """Читает параметры серии и временные ряды из run_info.txt."""
    time_val = m_val = l_val = k_val = seq_end_val = teta_val = None
    metric_values = []
    pairs_hist_values = []
    rib_values = []
    size_values = []
    dist_values = [] 
    
    try:
        with open("run_info.txt", "r") as f:
            content = f.read()
            time_match = re.search(r"Time\s*=\s*([\d.]+)", content, re.IGNORECASE)
            m_match = re.search(r"M\s*=\s*([\d.]+)", content, re.IGNORECASE)
            l_match = re.search(r"L\s*=\s*([\d.]+)", content, re.IGNORECASE)
            k_match = re.search(r"K\s*=\s*([-?[\d.]+)", content, re.IGNORECASE) 
            seq_match = re.search(r"sequence formation end\s*=\s*([\d.]+)", content, re.IGNORECASE)
            teta_match = re.search(r"(?:Teta|Theta)\s*=\s*([\d.]+)", content, re.IGNORECASE)
            
            metric_match = re.search(r"Metric\s*=\s*(.*)", content, re.IGNORECASE)
            pairs_hist_match = re.search(r"Pairs\s*hist\s*=\s*(.*)", content, re.IGNORECASE)
            rib_match = re.search(r"Rib\s*-\s*(.*)", content, re.IGNORECASE)
            size_match = re.search(r"Leanght\s*-\s*(.*)", content, re.IGNORECASE)
            dist_match = re.search(r"Dist\s*-\s*(.*)", content, re.IGNORECASE)
            
            if time_match: time_val = float(time_match.group(1))
            if m_match: m_val = float(m_match.group(1))
            if l_match: l_val = float(l_match.group(1))
            if k_match: k_val = float(k_match.group(1))
            if seq_match: seq_end_val = float(seq_match.group(1))
            if teta_match: teta_val = float(teta_match.group(1))
            
            if metric_match:
                line = metric_match.group(1).split('\n')[0]
                metric_values = [float(x) for x in line.split()]

            if pairs_hist_match:
                line = pairs_hist_match.group(1).split('\n')[0]
                pairs_hist_values = [float(x) for x in line.split()]
            
            if rib_match:
                line = rib_match.group(1).split('\n')[0]
                rib_values = [float(x) for x in line.split()]

            if size_match:
                line = size_match.group(1).split('\n')[0]
                size_values = [float(x) for x in line.split()]

            if dist_match:
                line = dist_match.group(1).split('\n')[0]
                dist_values = [float(x) for x in line.split()]
                
    except FileNotFoundError:
        print("Ошибка: файл run_info.txt не найден.")
        sys.exit(1)
    
    return (time_val, m_val, l_val, k_val, seq_end_val, 
            metric_values, pairs_hist_values, rib_values, teta_val, size_values, dist_values)

def get_data(k, use_hel_mode):
    """Извлекает ряд вероятностей для спирали или структуры с номером k."""
    filename = "heliset_result.txt" if use_hel_mode else "output.txt"
    target_prefix = "Helix №" if use_hel_mode else "FOLDING №"
    try:
        with open(filename, "r") as f:
            lines = f.readlines()
        target = f"{target_prefix} {k}"
        for i, line in enumerate(lines):
            if target in line:
                offset = 5 if use_hel_mode else 11
                data_line = lines[i + offset].strip()
                values = [float(val) for val in data_line.split()]
                return values
        print(f"Ошибка: '{target}' не найден в {filename}")
        sys.exit(1)
    except FileNotFoundError:
        print(f"Ошибка: файл {filename} не найден.")
        sys.exit(1)

def main():
    """Выбирает данные по аргументам командной строки и строит указанные графики."""
    args = parse_args()
    (max_time, m_val, l_val, k_val, seq_end, 
     metric_values, pairs_hist_values, rib_values, teta_val, size_values, dist_values) = get_run_info()

    plt.figure(figsize=(12, 6))
    end_x = teta_val if teta_val is not None else max_time

    target_file = None
    plot_title = ""
    plot_color = 'coral'

    if args.ribo_hist is not None:
        target_file = f"ribo_hist_interval_{args.ribo_hist}.txt"
        plot_title = f"Ribosome Histogram: {target_file}"
        plot_color = 'coral'
    elif args.growhist is not None:
        target_file = f"poly_hist_interval_{args.growhist}.txt"
        plot_title = f"Growth Histogram: {target_file}"
        plot_color = 'mediumseagreen'

    if target_file:
        try:
            indices = []
            values = []
            with open(target_file, "r") as f:
                for line in f:
                    parts = line.split()
                    if len(parts) >= 2:
                        indices.append(float(parts[0]))
                        values.append(float(parts[1]))
            
            if not values:
                print(f"Файл {target_file} пуст.")
                sys.exit(1)

            plt.bar(indices, values, color=plot_color, edgecolor='black', alpha=0.7)
            max_idx = int(max(indices))
            ticks = [i for i in range(0, max_idx + 1) if i % 2 == 0]
            plt.xticks(ticks, rotation=45)
            plt.title(plot_title)
            plt.xlabel("Index (Even numbers)")
            plt.ylabel("Value")
            
        except FileNotFoundError:
            print(f"Ошибка: файл {target_file} не найден.")
            sys.exit(1)

    elif args.rib:
        if not rib_values:
            print("Ошибка: данные Rib не найдены.")
            sys.exit(1)
        x_rib = np.linspace(0, end_x, len(rib_values))
        
        if args.speed:
            if len(rib_values) < 2:
                print("Ошибка: недостаточно точек для расчета разностей скорости.")
                sys.exit(1)
            
            dy = np.diff(rib_values)
            dx = np.diff(x_rib)
            speed_values = np.where(dx != 0, dy / dx, 0.0)
            x_speed = (x_rib[:-1] + x_rib[1:]) / 2
            
            # АЛГОРИТМ СГЛАЖИВАНИЯ (Скользящее среднее)
            if args.smooth > 1:
                window = args.smooth
                if window > len(speed_values):
                    window = len(speed_values)
                
                # Создаем ядро свертки (равномерные веса)
                kernel = np.ones(window) / window
                # Сглаживаем. 'same' сохраняет исходный размер массива
                speed_values = np.convolve(speed_values, kernel, mode='same')
            
            label_text = f"Ribosome speed (smooth window = {args.smooth})" if args.smooth > 1 else "Instantaneous speed"
            plt.plot(x_speed, speed_values, color='darkorange', marker='x', markersize=2, 
                     label=label_text, alpha=0.8)
            plt.title(f"Ribosome Speed Trend (Teta = {end_x})")
            plt.ylabel("Speed (nucleotides / time)")
            plt.legend()
        else:
            plt.plot(x_rib, np.array(rib_values), color='firebrick', marker='o', markersize=3, 
                     label="Ribosome position", alpha=0.8)
            plt.title(f"Ribosome Movement (Teta = {end_x})")
            plt.ylabel("Position")

        plt.xlabel("Coordinate (0 to Teta)")

    elif args.size:
        if not size_values:
            print("Ошибка: данные Size не найдены.")
            sys.exit(1)
        x_size = np.linspace(0, end_x, len(size_values))
        plt.plot(x_size, size_values, color='forestgreen', marker='s', markersize=3, 
                 label="Size values", alpha=0.8)
        plt.title(f"Size progression (Teta = {end_x})")
        plt.xlabel("Coordinate (0 to Teta)")
        plt.ylabel("Size")

    elif args.dist:
        if not dist_values:
            print("Ошибка: данные Dist не найдены.")
            sys.exit(1)
        x_dist = np.linspace(0, end_x, len(dist_values))
        plt.plot(x_dist, dist_values, color='royalblue', marker='^', markersize=3, 
                 label="Distribution (Dist)", alpha=0.8)
        plt.title(f"Dist progression (Teta = {end_x})")
        plt.xlabel("Coordinate (0 to Teta)")
        plt.ylabel("Value")

    elif args.ribpassed:
        try:
            times = []
            with open("rib_passed.txt", "r") as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue
                    # Защита от текста: берем только правую часть после знака '='
                    if '=' in line:
                        part = line.split('=')[-1]
                    else:
                        part = line
                    
                    # Ищем любые числа (целые или с точкой)
                    matches = re.findall(r"[\d.]+", part)
                    for m in matches:
                        try:
                            times.append(float(m))
                        except ValueError:
                            pass
            
            if not times:
                print("Ошибка: в файле rib_passed.txt не найдено числовых данных.")
                sys.exit(1)
            
            # Фильтруем значения строго в промежутке от 0 до Teta (end_x)
            times = [t for t in times if 0 <= t <= end_x]
            if not times:
                print(f"Предупреждение: нет данных в промежутке от 0 до Teta ({end_x}).")
                sys.exit(1)
            
            # Строим гистограмму
            plt.hist(times, bins=80, range=(0, end_x), color='purple', edgecolor='black', alpha=0.7)
            plt.title(f"Ribosome Passing Times Histogram (0 to Teta = {end_x})")
            plt.xlabel("Time (seconds)")
            plt.ylabel("Frequency / Count")
            
        except FileNotFoundError:
            print("Ошибка: файл rib_passed.txt не найден.")
            sys.exit(1)

    elif args.hist:
        if not pairs_hist_values:
            print("Ошибка: данные Pairs hist не найдены")
            sys.exit(1)
        x_indices = np.arange(len(pairs_hist_values))
        plt.bar(x_indices, pairs_hist_values, color='skyblue', edgecolor='navy', alpha=0.8)
        plt.title(f"Pairs Histogram (M = {m_val})")
        plt.xticks(x_indices[::2])

    else:
        y_values = get_data(args.k, args.hel)
        x_values = np.linspace(0, max_time, len(y_values))
        plt.plot(x_values, y_values, marker='o', label=f"Folding/Helix {args.k}")
        if args.ter and l_val and k_val and not args.hel:
            plt.plot(x_values, l_val * (1 - np.exp(k_val * x_values)), '--', label="Theory")
        plt.legend()

    if args.log:
        plt.yscale('log')
    
    plt.grid(True, linestyle=':', alpha=0.6)
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main()
