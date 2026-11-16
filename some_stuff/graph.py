import numpy as np
import matplotlib.pyplot as plt

# 1. Загрузка данных из файла
# unpack=True автоматически разделяет столбцы в разные переменные
# Если в файле есть заголовки (текст в первой строке), добавьте аргумент skiprows=1
try:
    temperature, lambda_val = np.loadtxt('data.txt', unpack=True)
except ValueError:
    print("Ошибка чтения файла. Проверьте формат data.txt (должно быть два числовых столбца через пробел).")
    exit()

# 2. Вычисление значений для осей
x = 1 / temperature          # Обратная температура (1/T)

# Натуральный логарифм (ln). 
# Если нужен десятичный логарифм (lg), замените на np.log10(lambda_val)
y = np.log(lambda_val)       

# 3. Построение графика
plt.figure(figsize=(9, 6))

# Строим точки и соединяем их линией для наглядности
plt.plot(x, y, 'o-', color='royalblue', markersize=6, linewidth=1.5, label='Данные')

# 4. Оформление графика
plt.xlabel('1 / T (обратная температура)', fontsize=12)
plt.ylabel('ln(λ)', fontsize=12)
plt.title('Зависимость логарифма λ от обратной температуры', fontsize=14)

# Включаем сетку для удобства чтения
plt.grid(True, linestyle='--', alpha=0.6)
plt.legend(fontsize=11)

# Автоматически подгоняем размеры, чтобы ничего не обрезалось
plt.tight_layout()

# 5. Показ графика
plt.show()