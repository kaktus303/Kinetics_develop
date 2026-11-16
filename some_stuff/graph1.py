import numpy as np
import matplotlib.pyplot as plt

# 1. Загрузка данных из файла
try:
    # Вариант А: Если в первом столбце файла уже ЭНЕРГИЯ
    energy, lambda_val = np.loadtxt('data.txt', unpack=True)
    
    # =====================================================================
    # Вариант Б: Если в первом столбце ТЕМПЕРАТУРА, а нужна ЭНЕРГИЯ (E = k_B * T)
    # Закомментируйте строку выше (Вариант А) и раскомментируйте эти:
    # 
    # temperature, lambda_val = np.loadtxt('data.txt', unpack=True)
    # k_B = 8.617333262e-5  # Постоянная Больцмана в эВ/К (для Джоулей: 1.380649e-23)
    # energy = k_B * temperature
    # =====================================================================

except ValueError:
    print("Ошибка чтения файла. Проверьте формат data.txt (два числовых столбца через пробел).")
    exit()

# 2. Вычисление значений для осей
x = energy                 # Энергия (ось X)
y = np.log(lambda_val)     # Натуральный логарифм лямбда (ось Y)

# 3. Построение графика
plt.figure(figsize=(9, 6))

# Строим точки и соединяем их линией (цвет изменен для отличия от прошлого графика)
plt.plot(x, y, 'o-', color='darkorange', markersize=6, linewidth=1.5, label='Данные')

# 4. Оформление графика
plt.xlabel('Энергия (E)', fontsize=12)
plt.ylabel('ln(λ)', fontsize=12)
plt.title('Зависимость логарифма λ от энергии', fontsize=14)

# Включаем сетку
plt.grid(True, linestyle='--', alpha=0.6)
plt.legend(fontsize=11)

# Автоматически подгоняем размеры
plt.tight_layout()

# 5. Показ графика
plt.show()