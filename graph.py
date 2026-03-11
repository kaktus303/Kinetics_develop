import sys
import argparse
import matplotlib.pyplot as plt
import re
import numpy as np

def parse_args():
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
    # НОВЫЙ ФЛАГ ДЛЯ ЛОГАРИФМИЧЕСКОЙ ШКАЛЫ
    parser.add_argument("--log", action="store_true", 
                        help="Использовать логарифмическую шкалу для оси Y (актуально для -hist)")
    return parser.parse_args()

def get_run_info():
    time_val = m_val = l_val = k_val = seq_end_val = None
    metric_values = []
    pairs_hist_values = []
    try:
        with open("run_info.txt", "r") as f:
            content = f.read()
            time_match = re.search(r"Time\s*=\s*([\d.]+)", content, re.IGNORECASE)
            m_match = re.search(r"M\s*=\s*([\d.]+)", content, re.IGNORECASE)
            l_match = re.search(r"L\s*=\s*([\d.]+)", content, re.IGNORECASE)
            k_match = re.search(r"K\s*=\s*([-?[\d.]+)", content, re.IGNORECASE) 
            seq_match = re.search(r"sequence formation end\s*=\s*([\d.]+)", content, re.IGNORECASE)
            
            metric_match = re.search(r"Metric\s*=\s*(.*)", content, re.IGNORECASE)
            pairs_hist_match = re.search(r"Pairs hist\s*=\s*(.*)", content, re.IGNORECASE)
            
            if time_match: time_val = float(time_match.group(1))
            if m_match: m_val = float(m_match.group(1))
            if l_match: l_val = float(l_match.group(1))
            if k_match: k_val = float(k_match.group(1))
            if seq_match: seq_end_val = float(seq_match.group(1))
            
            if metric_match:
                line = metric_match.group(1).split('\n')[0]
                metric_values = [float(x) for x in line.split()]

            if pairs_hist_match:
                line = pairs_hist_match.group(1).split('\n')[0]
                pairs_hist_values = [float(x) for x in line.split()]
                
    except FileNotFoundError:
        print("Ошибка: файл run_info.txt не найден.")
        sys.exit(1)
    return time_val, m_val, l_val, k_val, seq_end_val, metric_values, pairs_hist_values

def get_data(k, use_hel_mode):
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
    except (IndexError, ValueError):
        print(f"Ошибка: не удалось прочитать данные в {filename}.")
        sys.exit(1)

def main():
    args = parse_args()
    max_time, m_val, l_val, k_val, seq_end, metric_values, pairs_hist_values = get_run_info()

    if max_time is None:
        print("Ошибка: не удалось найти необходимые значения в run_info.txt")
        sys.exit(1)

    plt.figure(figsize=(10, 6))
    
    if args.hist:
        if not pairs_hist_values:
            print("Ошибка: данные Pairs hist не найдены в run_info.txt")
            sys.exit(1)
            
        x_indices = np.arange(len(pairs_hist_values))
        bars = plt.bar(x_indices, pairs_hist_values, color='skyblue', edgecolor='navy', alpha=0.8)
        
        # Переключение шкалы в зависимости от флага --log
        if args.log:
            plt.yscale('log')
            plt.ylabel("Значение (Log scale)")
            plt.title(f"Pairs Histogram [LOG] (M = {m_val}, L = {l_val})")
            # Сетка для логарифмической шкалы
            plt.grid(True, which="both", ls="-", alpha=0.2)
        else:
            plt.ylabel("Значение")
            plt.title(f"Pairs Histogram (M = {m_val}, L = {l_val})")
            plt.grid(axis='y', linestyle='--', alpha=0.7)

        # Добавляем текстовые подписи над столбцами для точности
        for bar in bars:
            yval = bar.get_height()
            if yval > 0:
                plt.text(bar.get_x() + bar.get_width()/2, yval, f'{yval}', 
                         va='bottom', ha='center', fontsize=8)
        
        plt.xlabel("Индекс")
        plt.xticks(x_indices)

    else:
        # Стандартный график
        y_values = get_data(args.k, args.hel)
        num_points = len(y_values)
        x_values = np.linspace(0, max_time, num_points)
        
        label_text = f"Helix № {args.k}" if args.hel else f"Folding № {args.k}"
        plt.plot(x_values, y_values, marker='o', linestyle='-', markersize=4, 
                 label=f"Данные {label_text}", alpha=0.7)

        if args.metr:
            if metric_values:
                x_metr = np.linspace(0, max_time, len(metric_values))
                plt.plot(x_metr, metric_values, marker='s', linestyle='-', markersize=3,
                         label="Общая метрика (Metric)", color='orange', alpha=0.6)
        
        if args.end and seq_end is not None:
            plt.axvline(x=seq_end, color='red', linestyle='--', linewidth=1.5, 
                        label=f'Seq formation end ({seq_end})')
        
        if args.ter and l_val is not None and k_val is not None and not args.hel:
            y_theoretical = l_val * (1 - np.exp(k_val * x_values))
            plt.plot(x_values, y_theoretical, linestyle='--', color='green', linewidth=2,
                     label=f"Теория: L(1 - e^(kt))")
        
        # Поддержка --log и для обычных графиков, если нужно
        if args.log:
            plt.yscale('log')

        plt.title(f"Анализ {label_text} (M = {m_val}, L = {l_val}, k = {k_val})")
        plt.xlabel("Время (t)")
        plt.ylabel("Значение")
        plt.grid(True)
        plt.legend()

    plt.show()

if __name__ == "__main__":
    main()