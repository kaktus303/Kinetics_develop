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
    parser.add_argument("--log", action="store_true", 
                        help="Использовать логарифмическую шкалу для оси Y")
    parser.add_argument("--rib", action="store_true", 
                        help="Отобразить движение рибосомы (ось X от 0 до Teta, Y + 30)")
    return parser.parse_args()

def get_run_info():
    time_val = m_val = l_val = k_val = seq_end_val = teta_val = None
    metric_values = []
    pairs_hist_values = []
    rib_values = []
    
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
                
    except FileNotFoundError:
        print("Ошибка: файл run_info.txt не найден.")
        sys.exit(1)
    
    return (time_val, m_val, l_val, k_val, seq_end_val, 
            metric_values, pairs_hist_values, rib_values, teta_val)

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

def main():
    args = parse_args()
    (max_time, m_val, l_val, k_val, seq_end, 
     metric_values, pairs_hist_values, rib_values, teta_val) = get_run_info()

    plt.figure(figsize=(10, 6))
    
    if args.rib:
        if not rib_values:
            print("Ошибка: данные Rib не найдены.")
            sys.exit(1)
        
        end_x = teta_val if teta_val is not None else max_time
        x_rib = np.linspace(0, end_x, len(rib_values))
        
        # К значениям Y (позиция) прибавляем 30
        y_rib = np.array(rib_values) + 30
        
        plt.plot(x_rib, y_rib, color='firebrick', marker='o', markersize=3, 
                 label="Ribosome position (+30 offset)", alpha=0.8)
        
        plt.title(f"Ribosome Movement (Teta = {end_x}, Offset = +30)")
        plt.xlabel("Coordinate (0 to Teta)")
        plt.ylabel("Position + 30")
        if args.log:
            plt.yscale('log')
        plt.grid(True, linestyle=':', alpha=0.6)
        plt.legend()

    elif args.hist:
        if not pairs_hist_values:
            print("Ошибка: данные Pairs hist не найдены")
            sys.exit(1)
        x_indices = np.arange(len(pairs_hist_values))
        bars = plt.bar(x_indices, pairs_hist_values, color='skyblue', edgecolor='navy', alpha=0.8)
        if args.log: plt.yscale('log')
        plt.title(f"Pairs Histogram (M = {m_val})")
        plt.xticks(x_indices)

    else:
        y_values = get_data(args.k, args.hel)
        x_values = np.linspace(0, max_time, len(y_values))
        plt.plot(x_values, y_values, marker='o', label=f"Folding/Helix {args.k}")
        if args.ter and l_val and k_val and not args.hel:
            plt.plot(x_values, l_val * (1 - np.exp(k_val * x_values)), '--', label="Theory")
        plt.legend()
        plt.grid(True)

    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main()