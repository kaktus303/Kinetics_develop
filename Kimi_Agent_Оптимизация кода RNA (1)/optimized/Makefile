# ======= Настройки компилятора =======
CXX := g++

# Стандарт и общие флаги
CXXFLAGS := -std=c++17 -Wall -Wextra

# Оптимизация: -O2 + инструкции под ваш процессор (AVX и т.д.)
# Если нужно переносить бинарь на другие машины — уберите -march=native
CXXFLAGS += -O2 -march=native

# OpenMP: флаг нужен И на компиляцию, И на линковку
# (в старом Makefile он был только на линковке)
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
.PHONY: all clean clean_work rebuild run profile_run
