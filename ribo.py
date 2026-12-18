"""Строит гистограмму времени прохождения шпильки рибосомой."""

import re
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gamma

def main():
    """Сравнивает распределение времени прохождения шпильки с гамма-плотностью."""
    # 1. Считываем значение Teta (Time) из файла run_info.txt
    teta = None
    try:
        with open("run_info.txt", "r", encoding="utf-8") as f:
            for line in f:
                match = re.search(r'(?:Time|Teta)\s*=\s*([\d.]+)', line)
                if match:
                    teta = float(match.group(1))
                    break
    except FileNotFoundError:
        print("Ошибка: Файл run_info.txt не найден.")
        return

    if teta is None:
        print("Ошибка: Не удалось найти параметр Teta/Time в run_info.txt.")
        return

    # 2. Считываем все времена прохождения из rib_passed.txt
    try:
        with open("rib_passed.txt", "r", encoding="utf-8") as f:
            content = f.read()
        raw_times = np.array([float(x) for x in content.split()])
    except FileNotFoundError:
        print("Ошибка: Файл rib_passed.txt не найден.")
        return
    except ValueError:
        print("Ошибка: Файл rib_passed.txt содержит некорректные символы.")
        return

    # 3. Фильтрация данных
    epsilon = 1e-5
    not_finished_mask = raw_times >= (teta - epsilon)
    not_finished_count = np.sum(not_finished_mask)
    valid_times = raw_times[~not_finished_mask]

    # --- НОВЫЙ БЛОК: Расчет среднего времени ---
    if len(valid_times) > 0:
        mean_time = np.mean(valid_times)
    else:
        mean_time = 0.0
    # -------------------------------------------

    print(f"Всего симуляций: {len(raw_times)}")
    print(f"Не успели дойти: {not_finished_count}")
    print(f"Среднее время успешных: {mean_time:.3f} сек.")

    # 4. Построение нормированной гистограммы
    plt.figure(figsize=(10, 6))
    
    # Формируем текст для легенды гистограммы (добавлено среднее время)
    hist_label = (
        f"Данные симуляции\n"
        f"  Ср. время: {mean_time:.3f} с\n"
        f"  Не успели дойти: {not_finished_count}"
    )

    counts, bins, patches = plt.hist(
        valid_times, 
        bins=50, 
        range=(0, teta), 
        density=True, 
        alpha=0.6, 
        color='skyblue', 
        edgecolor='black',
        label=hist_label
    )

    # 5. Аппроксимация Гамма-распределением
    if len(valid_times) > 1:
        shape, loc, scale = gamma.fit(valid_times)
        
        # Теоретическое среднее самого Гамма-распределения для справки
        theoretical_mean = (shape * scale) + loc
        
        x_axis = np.linspace(0, teta, 1000)
        pdf_fitted = gamma.pdf(x_axis, shape, loc=loc, scale=scale)
        
        # Формируем текст для легенды аппроксимации
        gamma_label = (
            f"Гамма-аппроксимация\n"
            f"  Теор. ср. время: {theoretical_mean:.3f} с\n"
            f"  shape={shape:.2f}, loc={loc:.2f}, scale={scale:.2f}"
        )
        
        plt.plot(x_axis, pdf_fitted, 'r-', lw=2.5, label=gamma_label)
    else:
        print("Предупреждение: Недостаточно данных для аппроксимации.")

    # Настройки оформления графика
    plt.xlim(0, teta)
    plt.xlabel('Время прохождения шпильки (секунды)', fontsize=11)
    plt.ylabel('Плотность вероятности (Нормированная)', fontsize=11)
    plt.title('Распределение времен прохождения шпильки рибосомой', fontsize=12, fontweight='bold')
    
    # loc='upper right' аккуратно разместит легенду в правом верхнем углу
    plt.legend(loc='upper right', fontsize=10, framealpha=0.9)
    plt.grid(True, linestyle='--', alpha=0.5)

    # Сохранение результата
    plt.tight_layout()
    plt.savefig('ribosome_gamma_distribution.png', dpi=300)
    plt.show()

if __name__ == "__main__":
    main()
