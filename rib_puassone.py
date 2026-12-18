"""Сравнивает частоты успешных прохождений в группах запусков с распределением Пуассона."""

import os
import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import poisson

def main():
    """Группирует запуски и сравнивает число прохождений до порога с законом Пуассона."""
    data_file = "rib_passed.txt"
    if not os.path.exists(data_file):
        print(f"❌ Файл {data_file} не найден.")
        return

    # 1. Читаем непрерывные времена
    with open(data_file, "r") as f:
        times = np.array([float(x) for x in f.read().split()])
    
    total_runs = len(times)
    print(f"📊 Всего симуляций в файле: {total_runs}")

    # 2. НАСТРОЙКИ ДИСКРЕТИЗАЦИИ
    # Фиксируем контрольное время (например, 0.75 секунды)
    T0 = 0.75 
    # Размер одной группы (батча) симуляций
    batch_size = 25 
    
    # 3. Переводим время в бинарный признак (1 - успела до T0, 0 - не успела)
    successes = (times < T0).astype(int)
    
    # Разбиваем массив на равные группы по batch_size элементов
    num_batches = total_runs // batch_size
    successes = successes[:num_batches * batch_size] # отрезаем остаток
    batches = successes.reshape(num_batches, batch_size)
    
    # Считаем количество успехов в каждой группе
    # Теперь наши данные — это целые числа (сколько рибосом из 25 успело добежать)
    counts = np.sum(batches, axis=1)
    
    # 4. Аппроксимация Пуассоном
    # Для распределения Пуассона параметр lambda — это просто среднее значение полученных штук
    lam = np.mean(counts)
    
    print(f"📦 Сформировано групп (батчей): {num_batches} по {batch_size} симуляций в каждой")
    print(f"⏱️ Контрольное время T0: {T0} сек.")
    print(f"🎯 Интенсивность Пуассона (λ - среднее число успехов в группе): {lam:.4f}")

    # 5. СТРОИМ ДИСКРЕТНЫЙ ГРАФИК
    plt.figure(figsize=(10, 6))
    
    # Строим гистограмму для целых чисел (центрируем столбики по целым значениям)
    bins = np.arange(0, np.max(counts) + 2) - 0.5
    plt.hist(counts, bins=bins, color='mediumpurple', edgecolor='black', 
             alpha=0.7, density=True, label="Данные (число успехов в группе)")

    # Строим теоретические точки Пуассона (оно дискретное, поэтому рисуем маркерами)
    x_theoretical = np.arange(0, np.max(counts) + 1)
    y_theoretical = poisson.pmf(x_theoretical, lam)
    
    plt.plot(x_theoretical, y_theoretical, color='red', marker='o', linestyle='--', 
             linewidth=2, markersize=8, label=f"Теория Пуассона (λ = {lam:.2f})")

    # Настройка осей
    plt.title(f"Пуассоновское распределение числа успешных прохождений\n(в группах по {batch_size} симуляций за время < {T0}с)", 
              fontsize=12, fontweight='bold')
    plt.xlabel(f"Количество успевших рибосом в одной группе (из {batch_size})", fontsize=11)
    plt.ylabel("Доля групп (Вероятность)", fontsize=11)
    
    plt.xticks(x_theoretical)
    plt.grid(True, linestyle=':', alpha=0.5)
    plt.legend(fontsize=11)
    plt.tight_layout()
    
    output_image = "rib_true_poisson.png"
    plt.savefig(output_image, dpi=200)
    print(f"💾 График успешно сохранен в: {output_image}")
    plt.show()

if __name__ == "__main__":
    main()
