"""Сопоставляет времена прохождения шпильки с гамма-распределением."""

import os
import re
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import gamma

def get_teta_from_run_info():
    """Пытается прочитать точное значение Teta из run_info.txt"""
    if os.path.exists("run_info.txt"):
        try:
            with open("run_info.txt", "r") as f:
                content = f.read()
                match = re.search(r"(?:Teta|Theta)\s*=\s*([\d.]+)", content, re.IGNORECASE)
                if match:
                    return float(match.group(1))
        except Exception:
            pass
    return None

def main():
    """Сопоставляет полную гистограмму с кривой, подобранной по фильтрованной выборке."""
    data_file = "rib_passed.txt"
    if not os.path.exists(data_file):
        print(f"❌ ОШИБКА: Файл {data_file} не найден в текущей директории!")
        print("Запустите симуляцию или перенесите файл в папку со скриптом.")
        return

    # 1. Надежное чтение сплошного массива чисел
    print(f"⏳ Считывание данных из {data_file}...")
    with open(data_file, "r") as f:
        raw_data = f.read().split()
    
    times = np.array([float(x) for x in raw_data])
    total_points = len(times)
    print(f"📊 Успешно прочитано точек: {total_points}")

    if total_points == 0:
        print("❌ ОШИБКА: Файл пуст или не содержит чисел.")
        return

    # 2. Определение времени окончания симуляции (Teta)
    teta = get_teta_from_run_info()
    if teta is None:
        teta = np.max(times)
        print(f"⏱️ Значение Teta не найдено в run_info.txt. Определено по максимуму данных: {teta}")
    else:
        print(f"⏱️ Значение Teta из run_info.txt: {teta}")

    # 3. Фильтрация данных от артефакта обрыва симуляции
    # Убираем значения, которые вплотную подошли к Teta (запас 2%)
    threshold = teta * 0.98
    filtered_times = times[times < threshold]

    timeout_count = total_points - len(filtered_times)
    print(f"🧹 Обнаружено 'зависших' рибосом (достигших Teta): {timeout_count} ({(timeout_count/total_points)*100:.1f}%)")
    print(f"📉 Количество точек для математической аппроксимации: {len(filtered_times)}")

    if len(filtered_times) == 0:
        print(f"❌ ОШИБКА: После удаления значений >= {threshold} не осталось данных для расчета!")
        return

    # 4. Математическая аппроксимация (Фиттинг Гамма-распределения)
    # ФИТТИНГ ДЕЛАЕТСЯ ПО ОТФИЛЬТРОВАННЫМ ДАННЫМ (без выбросов)
    print("🧮 Расчет оптимальных параметров распределения...")
    shape, loc, scale = gamma.fit(filtered_times, floc=0)  # floc=0 фиксируем сдвиг на 0

    # Среднее время считаем по фактическим отфильтрованным данным
    mean_time_actual = np.mean(filtered_times)
    
    print("\n================ Результаты фиттинга ================")
    print(f"Параметр формы (k, эфф. число стадий):  {shape:.4f}")
    print(f"Параметр масштаба (theta, время стадии): {scale:.4f}")
    print(f"Параметр сдвига (loc, задержка старта): {loc:.4f}")
    print(f"Фактическое среднее время (по данным):  {mean_time_actual:.4f} сек.")
    print(f"Теоретическое среднее (k*θ):  {shape * scale:.4f} сек.")
    print("=====================================================\n")

    # 5. Отрисовка результатов
    plt.figure(figsize=(11, 6))

    # ГИСТОГРАММА ПО ВСЕМ ДАННЫМ (включая выбросы на ~4.5с)
    plt.hist(times, bins=80, range=(0, teta), color='purple', edgecolor='black', 
             alpha=0.6, density=True, label="Данные симуляции")

    # Генерируем точки для построения плавной теоретической кривой
    # КРИВАЯ СТРОИТСЯ ПО ПАРАМЕТРАМ ПОЛУЧЕННЫМ ИЗ ОТФИЛЬТРОВАННЫХ ДАННЫХ
    x_curve = np.linspace(0, teta, 300)
    y_curve = gamma.pdf(x_curve, shape, loc, scale)

    # Строим кривую Гамма-распределения
    plt.plot(x_curve, y_curve, color='red', linewidth=3, 
             label=f"Гамма-аппроксимация\n(k = {shape:.2f}, θ = {scale:.2f})")

    # Оформление графика
    plt.title("Аппроксимация времени прохождения шпильки рибосомой", fontsize=14, fontweight='bold')
    plt.xlabel("Время прохождения (секунды)", fontsize=12)
    plt.ylabel("Плотность вероятности", fontsize=12)

    # Текстовый блок со статистикой прямо на графике
    stats_text = (f"Всего запусков: {total_points}\n"
                  f"Не успели дойти: {timeout_count}\n"
                  f"Ср. время прохождения: {mean_time_actual:.2f} с")
    plt.text(0.05, 0.95, stats_text, transform=plt.gca().transAxes, fontsize=10,
             verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.8))

    plt.xlim(0, teta)
    plt.grid(True, linestyle=':', alpha=0.6)
    plt.legend(fontsize=11, loc='upper right')
    plt.tight_layout()

    # Сохраняем результат в файл и показываем на экране
    output_image = "rib_gamma_approximation.png"
    plt.savefig(output_image, dpi=200)
    print(f"💾 График успешно сохранен в файл: {output_image}")
    plt.show()

if __name__ == "__main__":
    main()
