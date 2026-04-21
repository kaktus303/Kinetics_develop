# ======= Настройки компилятора =======
CXX := g++
# CXXFLAGS := -std=c++17 -Wall -Wextra -O2
# INCLUDES := -I.

# ======= Файлы проекта =======
# SRC := main.cpp \
#        folding.cpp \
#        heliset.cpp \
#        helix.cpp \
#        loop.cpp \
#        slid_helix.cpp \
#        structure.cpp
SRC := 	   globals.cpp \
	   pair.cpp \
		main.cpp \
       helix.cpp \
	   heliset.cpp \
	   energy_calculations.cpp \
	   folding.cpp \
	   generate_perehod.cpp \
	   perehod.cpp \
 	   structure.cpp \
 	   approxim.cpp \


OBJ := $(SRC:.cpp=.o)
TARGET := rna_simulator

# ======= Правила сборки =======
all: $(TARGET)

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $^ -fopenmp

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

# ======= Служебные цели =======
clean:
	-rm  $(OBJ) $(TARGET)
	-rm  $(TARGET)
	-rm output.txt
	-rm logging.txt
	-rm heliset.txt
	-rm trajectory.txt
	-rm run_info.txt
	-rm heliset_result.txt
	-rm pairset.txt
	-rm poly_hist_interval_0.txt
	-rm poly_hist_interval_1.txt
	-rm poly_hist_interval_2.txt
	-rm ribo_hist_interval_0.txt
	-rm ribo_hist_interval_1.txt
	-rm ribo_hist_interval_3.txt

clean_work:
	-rm  $(OBJ) $(TARGET)
	
rebuild: clean all

# ======= Отладка =======
run: $(TARGET)
	./$(TARGET)

# ======= Фиктивные цели =======
.PHONY: all clean rebuild run
