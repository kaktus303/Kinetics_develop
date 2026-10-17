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

def power_law_cdf(t, A, k):
    """Степенная функция для CDF: A * t^k"""
    return A * t**k

def analyze_cdf(small_times, max_small_t):
    """Анализ степенного роста через CDF с обычным нелинейным МНК"""
    print("\n" + "="*70)
    print(" АНАЛИЗ СТЕПЕННОГО РОСТА ЧЕРЕЗ CDF (обычный МНК)")
    print("="*70)
    
    small_times_sorted = np.sort(small_times)
    n = len(small_times_sorted)
    empirical_cdf = np.arange(1, n + 1) / n

    print(f"Интервал анализа: от {np.min(small_times):.5f} с до {max_small_t} с")
    print(f"Количество точек: {n}")
    print(f"\n🔍 Подгонка степенной функции CDF(t) = A * t^k через нелинейный МНК...")
    
    # Начальные параметры: A=1, k=1
    p0 = [1.0, 1.0]
    
    try:
        # Нелинейный МНК в исходных координатах
        params, covariance = curve_fit(power_law_cdf, small_times_sorted, empirical_cdf, p0=p0, maxfev=10000)
        A_fit, k_fit = params
        
        # Стандартные ошибки параметров
        perr = np.sqrt(np.diag(covariance))
        
        # Расчет R² в исходных координатах
        cdf_predicted = power_law_cdf(small_times_sorted, A_fit, k_fit)
        ss_res = np.sum((empirical_cdf - cdf_predicted)**2)
        ss_tot = np.sum((empirical_cdf - np.mean(empirical_cdf))**2)
        r_squared = 1 - (ss_res / ss_tot) if ss_tot > 0 else 0

        print(f"\nРезультаты аппроксимации:")
        print(f"  Параметр A (амплитуда): {A_fit:.4f} ± {perr[0]:.4f}")
        print(f"  Параметр k (показатель степени): {k_fit:.4f} ± {perr[1]:.4f}")
        print(f"  Коэффициент детерминации R²: {r_squared:.4f}")
        print(f"\nИнтерпретация:")
        print(f"  • Доля прошедших рибосом (CDF) растет как ~ {A_fit:.3f} * t^{k_fit:.2f}")
        print(f"  • Плотность вероятности (PDF) растет как ~ t^{k_fit-1:.2f}")
        
        if r_squared > 0.95:
            print(f"\n✅ ВЫВОД: Отличное соответствие степенному закону!")
        elif r_squared > 0.85:
            print(f"\n🟡 ВЫВОД: Умеренное соответствие степенному закону.")
        else:
            print(f"\n🔴 ВЫВОД: Слабое соответствие. Степенной рост не доминирует.")
    except Exception as e:
        print(f"❌ Ошибка при фиттинге: {e}")
        return None, None, None, None, None
    
    print("="*70)

    return A_fit, k_fit, r_squared, small_times_sorted, empirical_cdf

def plot_cdf(A_fit, k_fit, r_squared, small_times_sorted, empirical_cdf, max_small_t):
    """Построение графика для CDF метода"""
    if A_fit is None:
        print("❌ Пропуск построения графика: фиттинг не удался.")
        return
    
    print("\n🎨 Строим график CDF...")
    
    fig, axes = plt.subplots(1, 2, figsize=(16, 6))

    # Левый график: обычный масштаб с аппроксимацией
    ax1 = axes[0]
    ax1.plot(small_times_sorted, empirical_cdf, 'o', color='blue', 
             markersize=4, alpha=0.7, label='Эмпирическая CDF', zorder=5)

    # Плавная кривая аппроксимации
    t_curve = np.linspace(np.min(small_times_sorted), max_small_t, 300)
    cdf_curve = power_law_cdf(t_curve, A_fit, k_fit)
    ax1.plot(t_curve, cdf_curve, '-', color='red', linewidth=2, 
             label=f'Степенная аппроксимация: {A_fit:.3f}·t^{k_fit:.2f}')

    ax1.set_title(f"Метод CDF: Степенной рост (обычный масштаб)", fontsize=13, fontweight='bold')
    ax1.set_xlabel("Время (с)", fontsize=11)
    ax1.set_ylabel("Доля прошедших рибосом", fontsize=11)
    ax1.grid(True, linestyle=':', alpha=0.6)
    ax1.legend(fontsize=10)

    stats_text = (f"A = {A_fit:.3f}\n"
                  f"k = {k_fit:.3f}\n"
                  f"R² = {r_squared:.3f}\n"
                  f"Точек: {len(small_times_sorted)}")
    ax1.text(0.05, 0.95, stats_text, transform=ax1.transAxes, fontsize=10,
             verticalalignment='top', bbox=dict(boxstyle='round', facecolor='wheat', alpha=0.8))

    # Правый график: log-log масштаб для визуальной проверки степенного закона
    ax2 = axes[1]
    ax2.loglog(small_times_sorted, empirical_cdf, 'o', color='blue', 
               markersize=4, alpha=0.7, label='Эмпирическая CDF', zorder=5)
    ax2.loglog(t_curve, cdf_curve, '-', color='red', linewidth=2, 
               label=f'Степенная аппроксимация')

    ax2.set_title(f"Метод CDF: Проверка степенного закона (log-log)", fontsize=13, fontweight='bold')
    ax2.set_xlabel("Время (с) [log scale]", fontsize=11)
    ax2.set_ylabel("Доля прошедших рибосом [log scale]", fontsize=11)
    ax2.grid(True, which="both", linestyle=':', alpha=0.6)
    ax2.legend(fontsize=10)

    plt.suptitle(f"Анализ степенного роста на малых временах (t ≤ {max_small_t} с)", 
                 fontsize=14, fontweight='bold', y=1.02)
    plt.tight_layout()

    output_image = "rib_powerlaw_cdf.png"
    plt.savefig(output_image, dpi=200)
    print(f" График CDF сохранен: {output_image}")
    plt.show()
    plt.close(fig)
    print("✅ График CDF показан и закрыт.")

def main():
    data_file = "rib_passed.txt"
    if not os.path.exists(data_file):
        print(f"❌ ОШИБКА: Файл {data_file} не найден в текущей директории!")
        return

    print(f"⏳ Считывание данных из {data_file}...")
    with open(data_file, "r") as f:
        raw_data = f.read().split()
    
    times = np.array([float(x) for x in raw_data])
    total_points = len(times)
    print(f"📊 Успешно прочитано точек: {total_points}")

    if total_points == 0:
        print("❌ ОШИБКА: Файл пуст.")
        return

    teta = get_teta_from_run_info()
    if teta is None:
        teta = np.max(times)
        print(f"⏱️ Значение Teta не найдено. Определено по максимуму: {teta}")
    else:
        print(f"️ Значение Teta из run_info.txt: {teta}")

    threshold = teta * 0.98
    filtered_times = times[times < threshold]
    timeout_count = total_points - len(filtered_times)
    
    print(f" Отфильтровано 'зависших' рибосом: {timeout_count} ({(timeout_count/total_points)*100:.1f}%)")
    print(f"📉 Точек для анализа: {len(filtered_times)}")

    if len(filtered_times) == 0:
        print("❌ ОШИБКА: Не осталось данных после фильтрации!")
        return

    max_small_t = 0.04
    print(f"\n Анализ степенного роста на малых временах (t ≤ {max_small_t} с)...")
    
    small_times = filtered_times[filtered_times <= max_small_t]
    small_times = small_times[small_times > 0]
    
    print(f" Точек в интервале малых времен: {len(small_times)}")
    
    if len(small_times) < 10:
        print(f"⚠️ ПРЕДУПРЕЖДЕНИЕ: В интервале до {max_small_t} с слишком мало точек ({len(small_times)}).")
        return

    # Анализ через CDF с обычным МНК
    A_fit, k_fit, r_squared, small_times_sorted, empirical_cdf = analyze_cdf(small_times, max_small_t)

    # Построение графика
    plot_cdf(A_fit, k_fit, r_squared, small_times_sorted, empirical_cdf, max_small_t)
    
    print("\n✅ АНАЛИЗ ЗАВЕРШЕН.")

if __name__ == "__main__":
    main()