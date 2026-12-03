import os
import re
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit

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

def exponential_pdf(t, A, lambda_param):
    """Функция экспоненциальной плотности вероятности: A * exp(-λ * t)"""
    return A * np.exp(-lambda_param * t)

def main():
    data_file = "rib_passed.txt"
    if not os.path.exists(data_file):
        print(f"❌ ОШИБКА: Файл {data_file} не найден в текущей директории!")
        return

    # 1. Чтение данных
    print(f"⏳ Считывание данных из {data_file}...")
    with open(data_file, "r") as f:
        raw_data = f.read().split()
    
    times = np.array([float(x) for x in raw_data])
    total_points = len(times)
    print(f"📊 Успешно прочитано точек: {total_points}")

    if total_points == 0:
        print("❌ ОШИБКА: Файл пуст.")
        return

    # 2. Определение Teta и фильтрация таймаутов
    teta = get_teta_from_run_info()
    if teta is None:
        teta = np.max(times)
        print(f"⏱️ Значение Teta не найдено. Определено по максимуму: {teta}")
    else:
        print(f"⏱️ Значение Teta из run_info.txt: {teta}")

    threshold = teta * 0.98
    filtered_times = times[times < threshold]
    timeout_count = total_points - len(filtered_times)
    
    print(f"🧹 Отфильтровано 'зависших' рибосом: {timeout_count} ({(timeout_count/total_points)*100:.1f}%)")
    print(f"📉 Точек для анализа: {len(filtered_times)}")

    if len(filtered_times) == 0:
        print("❌ ОШИБКА: Не осталось данных после фильтрации!")
        return

    # 3. Выделение хвоста и сдвиг
    cutoff = 0.005
    print(f"\n🔍 Выделение хвоста распределения (t > {cutoff} с)...")
    
    tail_times = filtered_times[filtered_times > cutoff]
    print(f"   Точек в хвосте: {len(tail_times)}")
    
    if len(tail_times) < 30:
        print(f"⚠️ ПРЕДУПРЕЖДЕНИЕ: Слишком мало точек в хвосте ({len(tail_times)}).")
        return

    # Сдвигаем время, чтобы хвост начинался с 0
    tail_times_shifted = tail_times - cutoff
    print(f"   Данные сдвинуты на {cutoff} с. Новый диапазон: [{np.min(tail_times_shifted):.4f}, {np.max(tail_times_shifted):.4f}] с")

    # 4. Построение гистограммы (PDF) для аппроксимации
    num_bins = 40
    counts, bin_edges = np.histogram(tail_times_shifted, bins=num_bins, density=True)
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

    # Для МНК убираем пустые бины, чтобы они не искажали фиттинг
    valid_mask = counts > 0
    x_fit = bin_centers[valid_mask]
    y_fit = counts[valid_mask]

    if len(x_fit) < 5:
        print("⚠️ Слишком мало заполненных бинов для аппроксимации.")
        return

    # 5. Классический МНК (аппроксимация гистограммы)
    print("\n" + "="*70)
    print("📊 АППРОКСИМАЦИЯ ХВОСТА ЭКСПОНЕНТОЙ (МНК по гистограмме)")
    print("="*70)
    print("Минимизируем сумму квадратов отклонений высоты столбцов от кривой A·exp(-λ·t)")
    
    # Начальные параметры: A = макс. высота гистограммы, λ = 1.0
    p0 = [np.max(y_fit), 1.0]
    
    try:
        params, covariance = curve_fit(exponential_pdf, x_fit, y_fit, p0=p0, maxfev=10000)
        A_fit, lambda_fit = params
        
        # Расчет R² для качества подгонки гистограммы
        y_predicted = exponential_pdf(x_fit, A_fit, lambda_fit)
        ss_res = np.sum((y_fit - y_predicted)**2)
        ss_tot = np.sum((y_fit - np.mean(y_fit))**2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0

        print(f"\nРезультаты аппроксимации:")
        print(f"  Параметр A (амплитуда): {A_fit:.4f}")
        print(f"  Параметр λ (скорость затухания): {lambda_fit:.4f} 1/с")
        print(f"  Характерное время (1/λ): {1/lambda_fit:.4f} с")
        print(f"  R² (качество подгонки гистограммы): {r_squared:.4f}")
        print()
        
        if r_squared > 0.90:
            print("✅ ВЫВОД: Отличное визуальное соответствие экспоненте!")
        elif r_squared > 0.75:
            print("🟡 ВЫВОД: Умеренное соответствие. Есть отклонения от идеальной экспоненты.")
        else:
            print("🔴 ВЫВОД: Слабое соответствие. Форма хвоста не является экспоненциальной.")
    except Exception as e:
        print(f"❌ Ошибка при фиттинге: {e}")
        return
    print("="*70 + "\n")

    # 6. Визуализация
    plt.figure(figsize=(10, 6))

    # Рисуем гистограмму хвоста
    plt.bar(bin_centers, counts, width=np.diff(bin_edges), color='skyblue', 
            edgecolor='black', alpha=0.7, label='Гистограмма хвоста (PDF)')

    # Рисуем аппроксимирующую кривую
    x_curve = np.linspace(0, np.max(tail_times_shifted), 300)
    y_curve = exponential_pdf(x_curve, A_fit, lambda_fit)
    plt.plot(x_curve, y_curve, color='red', linewidth=3, 
             label=f'Экспоненциальная аппроксимация\n(A = {A_fit:.2f}, λ = {lambda_fit:.2f})')

    # Оформление
    plt.title(f"Аппроксимация хвоста распределения (t > {cutoff} с)", fontsize=14, fontweight='bold')
    plt.xlabel(f"Сдвинутое время t - {cutoff} (секунды)", fontsize=12)
    plt.ylabel("Плотность вероятности", fontsize=12)
    
    stats_text = (f"Точек в хвосте: {len(tail_times)}\n"
                  f"λ = {lambda_fit:.3f} 1/с\n"
                  f"R² = {r_squared:.3f}")
    plt.text(0.05, 0.95, stats_text, transform=plt.gca().transAxes, fontsize=11,
             verticalalignment='top', bbox=dict(boxstyle='round', facecolor='white', alpha=0.9))

    plt.xlim(0, np.max(tail_times_shifted) * 1.05)
    plt.grid(True, linestyle=':', alpha=0.6)
    plt.legend(fontsize=11, loc='upper right')
    plt.tight_layout()

    # Сохранение и показ
    output_image = "rib_tail_exponential_pdf.png"
    plt.savefig(output_image, dpi=200)
    print(f"💾 График успешно сохранен в файл: {output_image}")
    plt.show()

if __name__ == "__main__":
    main()