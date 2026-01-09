import sys
import argparse
import matplotlib.pyplot as plt
import re

def parse_args():
    parser = argparse.ArgumentParser(description="Анализ результатов симуляции РНК")
    # nargs='?' делает аргумент необязательным, default=0 задает значение по умолчанию
    parser.add_argument("k", type=int, nargs='?', default=0, help="Номер фолдинга (K), по умолчанию 0")
    return parser.parse_args()

def get_run_info():
    time_val = None
    m_val = None
    try:
        with open("run_info.txt", "r") as f:
            content = f.read()
            # Ищем time = x и M = y с помощью регулярных выражений
            time_match = re.search(r"Time\s*=\s*([\d.]+)", content)
            m_match = re.search(r"M\s*=\s*([\d.]+)", content)
            
            if time_match:
                time_val = float(time_match.group(1))
            if m_match:
                m_val = float(m_match.group(1))
    except FileNotFoundError:
        print("Ошибка: файл run_info.txt не найден.")
        sys.exit(1)
        
    return time_val, m_val

def get_folding_data(k):
    try:
        with open("output.txt", "r") as f:
            lines = f.readlines()
            
        target = f"FOLDING № {k}"
        for i, line in enumerate(lines):
            if target in line:
                # Берем строку, которая находится на 5 строк ниже (индекс i + 5)
                data_line = lines[i + 5].strip()
                # Преобразуем строку с числами в список float
                values = [float(val) for val in data_line.split()]
                return values
        
        print(f"Ошибка: 'Foldings № {k}' не найден в output.txt")
        sys.exit(1)
    except FileNotFoundError:
        print("Ошибка: файл output.txt не найден.")
        sys.exit(1)
    except (IndexError, ValueError):
        print("Ошибка: не удалось прочитать данные на 5 строк ниже указанной метки.")
        sys.exit(1)

def main():
    args = parse_args()
    max_time, m_val = get_run_info()
    
    if max_time is None:
        print("Ошибка: не удалось найти значение time в run_info.txt")
        sys.exit(1)

    y_values = get_folding_data(args.k)
    # y_values.insert(0, 0.0)
    # Создаем ось X: равномерно распределенные точки от 0 до max_time
    num_points = len(y_values)
    x_values = [i * (max_time / (num_points - 1)) for i in range(num_points)]

    # Построение графика
    plt.figure(figsize=(10, 6))
    plt.plot(x_values, y_values, marker='o', linestyle='-', markersize=4)
    plt.title(f"График функции для Foldings № {args.k} (M = {m_val})")
    plt.xlabel("Время (t)")
    plt.ylabel("Значение функции")
    plt.grid(True)
    plt.show()

if __name__ == "__main__":
    main()