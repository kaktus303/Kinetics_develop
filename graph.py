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
    # Добавляем флаг --hel
    parser.add_argument("--hel", action="store_true", 
                        help="Использовать файл heliset_result.txt и искать 'Helix № k'")
    return parser.parse_args()

def get_run_info():
    time_val = m_val = l_val = k_val = None
    try:
        with open("run_info.txt", "r") as f:
            content = f.read()
            time_match = re.search(r"Time\s*=\s*([\d.]+)", content, re.IGNORECASE)
            m_match = re.search(r"M\s*=\s*([\d.]+)", content, re.IGNORECASE)
            l_match = re.search(r"L\s*=\s*([\d.]+)", content, re.IGNORECASE)
            k_match = re.search(r"K\s*=\s*([-?[\d.]+)", content, re.IGNORECASE) 
            
            if time_match: time_val = float(time_match.group(1))
            if m_match: m_val = float(m_match.group(1))
            if l_match: l_val = float(l_match.group(1))
            if k_match: k_val = float(k_match.group(1))
    except FileNotFoundError:
        print("Ошибка: файл run_info.txt не найден.")
        sys.exit(1)
    return time_val, m_val, l_val, k_val

def get_data(k, use_hel_mode):
    # Выбираем файл и целевую строку в зависимости от флага
    filename = "heliset_result.txt" if use_hel_mode else "output.txt"
    target_prefix = "Helix №" if use_hel_mode else "FOLDING №"
    
    try:
        with open(filename, "r") as f:
            lines = f.readlines()

        target = f"{target_prefix} {k}"
        for i, line in enumerate(lines):
            if target in line:
                # Берем данные на 7 строк ниже, как в исходном коде
                if use_hel_mode:
                    data_line = lines[i + 5].strip()
                else:
                    data_line = lines[i + 7].strip()
                values = [float(val) for val in data_line.split()]
                return values

        print(f"Ошибка: '{target}' не найден в {filename}")
        sys.exit(1)
    except FileNotFoundError:
        print(f"Ошибка: файл {filename} не найден.")
        sys.exit(1)
    except (IndexError, ValueError):
        print(f"Ошибка: не удалось прочитать данные в {filename} (проверьте структуру файла).")
        sys.exit(1)

def main():
    args = parse_args()
    max_time, m_val, l_val, k_val = get_run_info()

    if max_time is None:
        print("Ошибка: не удалось найти необходимые значения в run_info.txt")
        sys.exit(1)

    # Получаем данные с учетом флага --hel
    y_values = get_data(args.k, args.hel)
    num_points = len(y_values)
    
    x_values = np.linspace(0, max_time, num_points)

    plt.figure(figsize=(10, 6))
    
    label_text = f"Helix № {args.k}" if args.hel else f"Folding № {args.k}"
    plt.plot(x_values, y_values, marker='o', linestyle='-', markersize=4, 
             label=f"Данные {label_text}", alpha=0.7)
    
    if l_val is not None and k_val is not None and not args.hel:
        y_theoretical = l_val * (1 - np.exp(k_val * x_values))
        plt.plot(x_values, y_theoretical, linestyle='--', color='red', linewidth=2,
                 label=f"Теория: L(1 - e^(kt))")

    plt.title(f"Анализ {label_text} (M = {m_val}, L = {l_val}, k = {k_val})")
    plt.xlabel("Время (t)")
    plt.ylabel("Значение функции")
    plt.grid(True)
    plt.legend()
    plt.show()
 
if __name__ == "__main__":
    main()