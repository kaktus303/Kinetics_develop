#pragma once
#include <memory>
#include "folding.hpp"
class foldings;
class perehod
{
public:
    // 🔹 Указатель на структуру foldings, в которую осуществляется переход
    int target_index; // Индекс спирали/пары, которая меняется
    bool is_forming;  // true - образование, false - разрушение
    double constant;  // Кинетическая константа (скорость)
    perehod(int idx, bool form, double k);
    perehod() = default;
    perehod(const perehod &p);
    perehod(perehod &&) = default;
    perehod(perehod &p);
};
