// Изменение одной пары и соответствующая константа скорости.
#pragma once
#include <memory>
#include "folding.hpp"
class foldings;
class perehod
{
  public:
    // Индекс спирали/пары, которая меняется
    int target_index;
    bool is_forming; // true - образование, false - разрушение
    double constant; // Кинетическая константа (скорость)
    // Индекс в foldings_list текущего потока. До первого выбора перехода он неизвестен.
    int destination = -1;
    perehod(int idx, bool form, double k);
    perehod() = default;
    perehod(const perehod &p) = default;
    perehod(perehod &&) = default;
    perehod &operator=(const perehod &) = default;
};
