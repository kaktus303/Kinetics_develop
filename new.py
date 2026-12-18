"""Строит график пар координат из test.txt."""

import os
import matplotlib.pyplot as plt

# Имя файла с данными
file_name = 'test.txt'

x = []
y = []

# Проверяем, существует ли файл
if not os.path.exists(file_name):
    print(f"Ошибка: Файл '{file_name}' не найден в текущей директории!")
else:
    # Чтение данных из файла
    with open(file_name, 'r', encoding='utf-8') as file:
        for line_num, line in enumerate(file, 1):
            line = line.strip()
            # Пропускаем пустые строки
            if not line:
                continue
            
            try:
                # Разделяем строку по пробелам и переводим в числа
                coords = line.split()
                if len(coords) == 2:
                    x.append(float(coords[0]))
                    y.append(float(coords[1]))
                else:
                    print(f"Предупреждение: Строка {line_num} пропущена (неверный формат): '{line}'")
            except ValueError:
                print(f"Ошибка: Не удалось распознать числа в строке {line_num}: '{line}'")

    # Если точки успешно прочитаны, строим график
    if x and y:
        plt.figure(figsize=(8, 5))
        
        # Строим линию и отмечаем точки маркерами 'o'
        plt.plot(x, y, marker='o', linestyle='-', color='b', label='Линия графика')
        plt.scatter(x, y, color='red', zorder=5, label='Точки')  # Выделяем сами точки красным
        
        # Настройка внешнего вида
        plt.title('График по точкам из файла test.txt', fontsize=14)
        plt.xlabel('Ось X', fontsize=12)
        plt.ylabel('Ось Y', fontsize=12)
        plt.grid(True, linestyle='--', alpha=0.6)  # Добавляем сетку
        plt.legend()  # Отображаем легенду
        
        # Показываем график на экране
        plt.show()
    else:
        print("Данные для построения графика не найдены.")
