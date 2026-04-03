import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np

# Загружаем данные
df = pd.read_csv("ribosome_trajectory.txt", sep='\t', comment='#')

# Создаём 2D гистограмму (heatmap)
plt.figure(figsize=(12, 6))

# Вариант 1: Heatmap (рекомендую)
hist = plt.hist2d(df['Time'], df['Position_nt'], bins=[100, 50], 
                  cmap='viridis', density=True)
plt.colorbar(hist[3], label='Probability density')

plt.xlabel('Time (seconds)')
plt.ylabel('Ribosome position (nucleotides)')
plt.title('Distribution of ribosome position over time')
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()