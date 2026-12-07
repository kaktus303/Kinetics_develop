import argparse
import matplotlib.pyplot as plt
import numpy as np

# 0. Настройка обработки аргументов командной строки
parser = argparse.ArgumentParser(
    description="Построение графика зависимости ln(λ) от 1/T по трём файлам"
)
parser.add_argument(
    "-k",
    "--kelvin",
    action="store_true",
    help="Перевести температуру из файла (°C) в Кельвины перед расчетом",
)
parser.add_argument(
    "-a",
    "--approximate",
    action="store_true",
    help="Добавить линейную аппроксимацию (y = kx + b) для каждого набора",
)
args = parser.parse_args()

# Список файлов с данными
DATA_FILES = ["data1.txt", "data2.txt", "data3.txt"]

# Стили для каждого набора данных (цвет, маркер и подпись)
STYLES = [
    {"color": "royalblue", "marker": "o", "label_prefix": "default"},
    {"color": "forestgreen", "marker": "s", "label_prefix": "+1"},
    {"color": "darkorange", "marker": "^", "label_prefix": "+2"},
]

# 1. Загрузка данных из файлов
datasets = []
for fname in DATA_FILES:
    try:
        temperature, lambda_val = np.loadtxt(fname, unpack=True)
        datasets.append({"file": fname, "T": temperature, "λ": lambda_val})
    except ValueError:
        print(
            f"Ошибка чтения файла {fname}. Проверьте формат (должно быть два"
            " числовых столбца через пробел)."
        )
    except FileNotFoundError:
        print(f"Ошибка: файл {fname} не найден в текущей папке.")

if not datasets:
    print("Нет доступных данных для построения графика.")
    exit()

# 2. Перевод температуры в Кельвины, если указан флаг -k
if args.kelvin:
    print(
        "Флаг -k активирован: переводим температуру из °C в Кельвины (T_K = T_C +"
        " 273.15)"
    )
    for ds in datasets:
        ds["T"] = ds["T"] + 273.15

# 3. Запрос значения энергии через консоль
energy_input = input(
    "Введите значение энергии (например, 0.45 эВ или 43.4 кДж/моль, или Enter"
    " для пропуска): "
).strip()

# 4. Вычисление значений для осей и 5. Построение графика
plt.figure(figsize=(10, 6))

for ds, style in zip(datasets, STYLES):
    x = 1 / ds["T"]          # Обратная температура (1/T)
    y = np.log(ds["λ"])      # Натуральный логарифм λ

    # Сохраняем для возможного использования дальше
    ds["x"] = x
    ds["y"] = y

    plt.plot(
        x,
        y,
        linestyle="-",
        marker=style["marker"],
        color=style["color"],
        markersize=6,
        linewidth=1.5,
        label=f"{style['label_prefix']}: данные",
    )

# 6. Линейная аппроксимация для каждого набора, если указан флаг -a
if args.approximate:
    print("\n=== Результаты линейной аппроксимации ===")
    for ds, style in zip(datasets, STYLES):
        x, y = ds["x"], ds["y"]
        # np.polyfit(x, y, 1) возвращает коэффициенты [k, b] для y = k*x + b
        k, b = np.polyfit(x, y, 1)
        y_approx = k * x + b

        plt.plot(
            x,
            y_approx,
            "--",
            color=style["color"],
            linewidth=2,
            label=f"{style['label_prefix']}: y = {k:.3f}x + {b:.3f}",
        )

        print(f"[{ds['file']} → {style['label_prefix']}]")
        print(f"  Уравнение: y = {k:.4f}·x + {b:.4f}")
        print(f"  Коэффициент k (наклон): {k:.4f}")
        print(f"  Коэффициент b (сдвиг): {b:.4f}")
    print("=========================================\n")

# Добавляем пустой handle в легенду с подписью энергии, если она введена
if energy_input:
    plt.plot([], [], " ", label=f"Энергия: {energy_input}")

# 7. Оформление графика
plt.xlabel("1 / T (обратная температура, $K^{-1}$)", fontsize=12)
plt.ylabel("ln(λ)", fontsize=12)

# Динамический заголовок
title = "Зависимость ln(λ) от 1/T"
if args.kelvin:
    title += " (температура переведена в Кельвины)"
if args.approximate:
    title += " с линейной аппроксимацией"
plt.title(title, fontsize=14)

plt.grid(True, linestyle="--", alpha=0.6)
plt.legend(fontsize=10, loc="best")
plt.tight_layout()

# 8. Показ графика
plt.show()