# ======= Настройки компилятора =======
CXX := g++

# Стандарт и общие флаги
CXXFLAGS := -std=c++17 -Wall -Wextra

# Оптимизация: -O2 + инструкции под ваш процессор (AVX и т.д.)
# Если нужно переносить бинарь на другие машины — уберите -march=native
CXXFLAGS += -O2 -march=native

# OpenMP: параллельная версия (траектории разбегаются по потокам).
# Управление числом потоков — переменная окружения OMP_NUM_THREADS,
# например:  OMP_NUM_THREADS=8 ./rna_simulator
# Чтобы собрать последовательную версию — очистите переменную: OPENMP :=
OPENMP := -fopenmp

INCLUDES := -I.

# Режим отладки:  make DEBUG=1
# (-O0 -g, плюс -fno-omit-frame-pointer — пригодится для perf)
ifeq ($(DEBUG),1)
CXXFLAGS := -std=c++17 -Wall -Wextra -O0 -g -fno-omit-frame-pointer
endif

# Режим профилирования:  make PROFILE=1
# оптимизированная сборка + отладочная информация для perf record
ifeq ($(PROFILE),1)
CXXFLAGS += -g -fno-omit-frame-pointer
endif

# ======= Файлы проекта =======
SRC :=	globals.cpp \
		pair.cpp \
		main.cpp \
		helix.cpp \
		heliset.cpp \
		energy_calculations.cpp \
		folding.cpp \
		generate_perehod.cpp \
		perehod.cpp \
		structure.cpp \
		approxim.cpp

OBJ := $(SRC:.cpp=.o)
TARGET := rna_simulator

# ======= Правила сборки =======
all: $(TARGET)

energy_calculations.o: turner2004/energy.hpp turner2004/tables.hpp

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $^ $(OPENMP)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(OPENMP) -c $< -o $@

# ======= Служебные цели =======
# Температуры серии из run_temperatures.sh — папки T<t>.
# Держать в синхронизации с TEMPS=(...) в run_temperatures.sh!
TEMPS := 25 30 37 45 50 55 60
TEMP_DIRS := $(addprefix T,$(TEMPS))

# Полная очистка, включая все сохранённые серии экспериментов.
clean: clean_work clean_temps
	rm -f -- output.txt logging.txt heliset.txt trajectory.txt ribosome_trajectory.txt \
		run_info.txt heliset_result.txt pairset.txt rib_passed.txt \
		poly_hist_interval_[0-9]*.txt ribo_hist_interval_[0-9]*.txt
	rm -f -- *.log bench_parallel_[0-9]*.csv openmp_comparison_M[0-9]*.csv perf.data perf.data.old
	rm -rf -- results .ompcheck __pycache__

# Удалить только температурные папки (сборка и текущие txt не трогаются)
clean_temps:
	-rm -rf $(TEMP_DIRS)

clean_work:
	-rm -f $(OBJ) $(TARGET)

# Пересборка сохраняет результаты экспериментов.
rebuild: clean_work
	$(MAKE) all

# ======= Отладка =======
run: $(TARGET)
	./$(TARGET)

# Профилирование: make profile_run — собрать (если надо) и снять perf record
profile_run: $(TARGET)
	perf record -g ./$(TARGET)

# ======= Фиктивные цели =======
.PHONY: all clean clean_temps clean_work rebuild run profile_run
