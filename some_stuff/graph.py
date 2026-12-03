import argparse
import matplotlib.pyplot as plt
import numpy as np

# 0. Настройка обработки аргументов командной строки
parser = argparse.ArgumentParser(
    description="Построение графика зависимости ln(λ) от 1/T"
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
    help="Добавить линейную аппроксимацию (y = kx + b)",
)
args = parser.parse_args()

# 1. Загрузка данных из файла
try:
  temperature, lambda_val = np.loadtxt("data.txt", unpack=True)
except ValueError:
  print(
      "Ошибка чтения файла. Проверьте формат data.txt (должно быть два числовых"
      " столбца через пробел)."
  )
  exit()
except FileNotFoundError:
  print("Ошибка: файл data.txt не найден в текущей папке.")
  exit()

# 2. Перевод температуры в Кельвины, если указан флаг -k
if args.kelvin:
  print(
      "Флаг -k активирован: переводим температуру из °C в Кельвины (T_K = T_C +"
      " 273.15)"
  )
  temperature = temperature + 273.15

# 3. Запрос значения энергии через консоль
energy_input = input(
    "Введите значение энергии (например, 0.45 эВ или 43.4 кДж/моль, или Enter"
    " для пропуска): "
).strip()

# 4. Вычисление значений для осей
x = 1 / temperature  # Обратная температура (1/T)
y = np.log(lambda_val)  # Натуральный логарифм λ

# 5. Построение графика
plt.figure(figsize=(9, 6))
plt.plot(x, y, "o-", color="royalblue", markersize=6, linewidth=1.5, label="Данные")

# 6. Линейная аппроксимация, если указан флаг -a
if args.approximate:
  # np.polyfit(x, y, 1) возвращает коэффициенты [k, b] для y = k*x + b
  k, b = np.polyfit(x, y, 1)

  # Генерируем точки для линии тренда
  y_approx = k * x + b

  # Строим линию тренда
  plt.plot(
      x,
      y_approx,
      "--",
      color="red",
      linewidth=2,
      label=f"Аппроксимация: y = {k:.3f}x + {b:.3f}",
  )

  # Выводим параметры в консоль
  print("\n=== Результаты линейной аппроксимации ===")
  print(f"Уравнение: y = {k:.4f}·x + {b:.4f}")
  print(f"Коэффициент k (наклон): {k:.4f}")
  print(f"Коэффициент b (сдвиг): {b:.4f}")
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
plt.legend(fontsize=11)
plt.tight_layout()

# 8. Показ графика
plt.show()