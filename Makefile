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
SRC := main.cpp \
       helix.cpp \
	   heliset.cpp \
	   energy_calculations.cpp \
		slid_helix.cpp \
	   globals.cpp \
	   folding.cpp \

OBJ := $(SRC:.cpp=.o)
TARGET := rna_simulator

# ======= Правила сборки =======
all: $(TARGET)

$(TARGET): $(OBJ)
	$(CXX) $(CXXFLAGS) $(INCLUDES) -o $@ $^

%.o: %.cpp
	$(CXX) $(CXXFLAGS) $(INCLUDES) -c $< -o $@

# ======= Служебные цели =======
clean:
	rm -f $(OBJ) $(TARGET)

rebuild: clean all

# ======= Отладка =======
run: $(TARGET)
	./$(TARGET)

# ======= Фиктивные цели =======
.PHONY: all clean rebuild run
