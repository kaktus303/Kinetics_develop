"""Показывает смену преобладающих структур РНК во времени."""

import matplotlib.pyplot as plt
import re
import numpy as np

def parse_output(filename):
    """Парсит output.txt и извлекает структуры и их временные ряды."""
    try:
        with open(filename, 'r', encoding='utf-8') as f:
            content = f.read()
    except FileNotFoundError:
        print(f"Файл {filename} не найден.")
        return None

    # Разделяем по блокам FOLDING
    foldings = re.split(r'={10,}FOLDING № \d+={10,}', content)[1:]
    data = []
    
    for fold in foldings:
        lines = [l.strip() for l in fold.strip().split('\n') if l.strip()]
        if not lines: continue
        
        struct = lines[0] # Сама структура ((((...))))
        num_pairs = struct.count('(') # Считаем реальное кол-во пар
        
        try:
            tg_idx = next(i for i, line in enumerate(lines) if "Time Graph :" in line)
            # Извлекаем все числа из строки после "Time Graph :"
            graph_line = lines[tg_idx + 1]
            time_vals = np.array([float(x) for x in graph_line.split()])
            
            data.append({
                'struct': struct, 
                'pairs': num_pairs, 
                'graph': time_vals
            })
        except Exception:
            continue
    return data

def get_smart_frames(data, num_frames=5):
    """
    Выбирает кадры, фокусируясь на динамике. 
    Если на 100% времени все структуры одинаковы, скрипт ищет моменты
    максимального разнообразия в начале.
    """
    if not data: return []
    
    total_steps = len(data[0]['graph'])
    
    # Чтобы не видеть "одно и то же", мы берем:
    # 0%, 2%, 5%, 15% и 100% от общего времени.
    # Именно в первые 10-15% происходит рост пар.
    time_indices = [
        0, 
        int(total_steps * 0.02), 
        int(total_steps * 0.05), 
        int(total_steps * 0.15), 
        total_steps - 1
    ]
    
    # Оставляем только уникальные и корректные индексы
    time_indices = sorted(list(set(idx for idx in time_indices if idx < total_steps)))

    frames = []
    for idx in time_indices:
        max_p = -1.0
        best_s = "...."
        best_n = 0
        
        for item in data:
            p = item['graph'][idx]
            if p > max_p:
                max_p = p
                best_s = item['struct']
                best_n = item['pairs']
        
        frames.append({'step': idx, 'struct': best_s, 'prob': max_p, 'pairs': best_n})
    return frames

def draw_final_plot(frames):
    """Рисует итоговую цепочку кадров."""
    fig, axes = plt.subplots(1, len(frames), figsize=(20, 5))
    fig.suptitle("Эволюция сворачивания: Доказательство пошаговой кинетики", fontsize=16, y=1.05)

    for i, f in enumerate(frames):
        ax = axes[i]
        
        # Основная визуализация структуры
        s_text = f['struct'] if f['struct'].strip() else "Open Chain"
        ax.text(0.5, 0.7, s_text, fontsize=12, ha='center', family='monospace', 
                fontweight='bold', bbox=dict(facecolor='white', edgecolor='blue', alpha=0.7))
        
        # Статистика кадра
        color = 'green' if f['pairs'] > 0 else 'red'
        stat_text = f"Число пар: {f['pairs']}\nВероятность: {f['prob']:.4f}"
        ax.text(0.5, 0.35, stat_text, fontsize=10, ha='center', color='black')
        
        # Тайминг
        ax.set_title(f"Время (шаг): {f['step']}", fontsize=11, style='italic')
        ax.axis('off')
        
        # Стрелка
        if i < len(frames) - 1:
            ax.annotate('', xy=(1.1, 0.5), xycoords='axes fraction', 
                        xytext=(1.0, 0.5), arrowprops=dict(arrowstyle="->", color='gray', lw=2))

    plt.tight_layout()
    plt.show()

# --- ВЫПОЛНЕНИЕ ---
results = parse_output('output.txt')
if results:
    evolution_frames = get_smart_frames(results)
    draw_final_plot(evolution_frames)
