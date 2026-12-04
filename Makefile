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

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $^ $(OPENMP)

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) $(OPENMP) -c $< -o $@

# ======= Служебные цели =======
# Температуры серии из run_temperatures.sh — папки T<t>.
# Держать в синхронизации с TEMPS=(...) в run_temperatures.sh!
TEMPS := 25 30 37 45 50 55 60
TEMP_DIRS := $(addprefix T,$(TEMPS))

clean:
	-rm -f $(OBJ) $(TARGET)
	-rm -f output.txt
	-rm -f logging.txt
	-rm -f heliset.txt
	-rm -f trajectory.txt
	-rm -f run_info.txt
	-rm -f heliset_result.txt
	-rm -f pairset.txt
	-rm -f rib_passed.txt
	-rm -f poly_hist_interval_0.txt
	-rm -f poly_hist_interval_1.txt
	-rm -f poly_hist_interval_2.txt
	-rm -f ribo_hist_interval_0.txt
	-rm -f ribo_hist_interval_1.txt
	-rm -f ribo_hist_interval_2.txt
	# Папки с результатами серии запусков по температурам (T25, T30, ...)
	-rm -rf $(TEMP_DIRS)

# Удалить только температурные папки (сборка и текущие txt не трогаются)
clean_temps:
	-rm -rf $(TEMP_DIRS)

clean_work:
	-rm -f $(OBJ) $(TARGET)

rebuild: clean all

# ======= Отладка =======
run: $(TARGET)
	./$(TARGET)

# Профилирование: make profile_run — собрать (если надо) и снять perf record
profile_run: $(TARGET)
	perf record -g ./$(TARGET)

# ======= Фиктивные цели =======
.PHONY: all clean clean_temps clean_work rebuild run profile_run
