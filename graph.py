import sys
import argparse
import matplotlib.pyplot as plt
import re
import numpy as np  # Добавили numpy для вычислений

def parse_args():
    parser = argparse.ArgumentParser(
        description="Анализ результатов симуляции РНК")
    parser.add_argument("k", type=int, nargs='?', default=0,
                        help="Номер фолдинга (K), по умолчанию 0")
    return parser.parse_args()

def get_run_info():
    time_val = m_val = l_val = k_val = None
    try:
        with open("run_info.txt", "r") as f:
            content = f.read()
            # Ищем параметры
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

def get_folding_data(k):
    try:
        with open("output.txt", "r") as f:
            lines = f.readlines()

        target = f"FOLDING № {k}"
        for i, line in enumerate(lines):
            if target in line:
                data_line = lines[i + 5].strip()
                values = [float(val) for val in data_line.split()]
                return values

        print(f"Ошибка: 'FOLDING № {k}' не найден в output.txt")
        sys.exit(1)
    except FileNotFoundError:
        print("Ошибка: файл output.txt не найден.")
        sys.exit(1)
    except (IndexError, ValueError):
        print("Ошибка: не удалось прочитать данные на 5 строк ниже указанной метки.")
        sys.exit(1)

def main():
    args = parse_args()
    # Теперь получаем все 4 параметра
    max_time, m_val, l_val, k_val = get_run_info()

    if max_time is None:
        print("Ошибка: не удалось найти необходимые значения в run_info.txt")
        sys.exit(1)

    y_values = get_folding_data(args.k)
    num_points = len(y_values)
    
    # Создаем массив X (t)
    x_values = np.linspace(0, max_time, num_points)

    # Построение графиков
    plt.figure(figsize=(10, 6))
    
    # 1. График данных из файла
    plt.plot(x_values, y_values, marker='o', linestyle='-', markersize=4, 
             label=f"Данные Folding № {args.k}", alpha=0.7)
    
    # 2. График теоретической функции y = L * (1 - e^(k*t))
    # Проверяем, удалось ли найти L и k
    if l_val is not None and k_val is not None:
        # В вашей формуле l_val(1 - e^(k_val * t)), обычно k отрицательный для насыщения
        # Если k_val в файле положительный, проверьте знак в формуле (часто используют -k*t)
        y_theoretical = l_val * (1 - np.exp(k_val * x_values))
        plt.plot(x_values, y_theoretical, linestyle='--', color='red', linewidth=2,
                 label=f"Теория: L(1 - e^(kt))")
    else:
        print("Предупреждение: L или k не найдены в run_info.txt, теор. график не построен.")

    plt.title(f"Анализ результатов (M = {m_val}, L = {l_val}, k = {k_val})")
    plt.xlabel("Время (t)")
    plt.ylabel("Значение функции")
    plt.grid(True)
    plt.legend()
    plt.show()

if __name__ == "__main__":
    main()