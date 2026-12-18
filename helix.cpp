// Координаты и последовательности двух плеч спирали.

#include <string>
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include "helix.hpp"
#include "globals.hpp"

using namespace GlobalConstants;

/// Извлекает плечи и выбирает порядок нитей для энергетической модели.
helix::helix(int A_par, int B_par, int C_par, int D_par, const std::string &seq)
    : A(A_par), B(B_par), C(C_par), D(D_par)
{
    Left = seq.substr(A, B - A + 1);
    // Правая цепь (обратная)
    std::string temp = seq.substr(C, D - C + 1);
    Right.assign(temp.rbegin(), temp.rend());
    // Порядок нитей влияет на результат, поскольку таблица стекинга
    // зеркально-несимметрична (gc/cg=-3.4 ккал, cg/gc=-2.0 ккал).
    // Старая модель: (Right, Left) — прежний порядок вызова, который давал
    // энергию "зеркальной" спирали; оставлен для бит-в-бит совместимости
    // со старыми результатами.
    if (energy_model == 0)
        energy = energy_calculation(Right, Left);
    else
        energy = energy_calculation(Left, Right);
}

/// Возвращает число пар в спирали.
int helix::length() const
{
    return std::min(B - A + 1, D - C + 1);
}

/// Сравнивает спирали по внешним границам A и D.
bool helix::operator<(const helix &other) const
{
    if (A != other.A)
        return A < other.A;
    return D < other.D;
}

/// Переводит основания a, c, g, u в индексы 0–3 для энергетических таблиц.
int seqcode(char c)
{
    if (c == 'a')
        return 0;
    else if (c == 'c')
        return 1;
    else if (c == 'g')
        return 2;
    else if (c == 'u')
        return 3;
    else
        return -1;
}

/// Вычисляет внешний вклад соседних оснований в старой модели.
double helix::mismatchpartout()
{
    return -MismatchGain[seqcode(main_sequence[A])][seqcode(main_sequence[C])][seqcode(main_sequence[A - 1])]
                        [seqcode(main_sequence[C - 1])];
}

/// Вычисляет внутренний вклад соседних оснований в старой модели.
double helix::mismatchpartin()
{

    return -MismatchGain[seqcode(main_sequence[B])][seqcode(main_sequence[D])][seqcode(main_sequence[B + 1])]
                        [seqcode(main_sequence[D + 1])];
}

/// Разворачивает координаты плеч в отдельные пары.
void helix::get_pairs()
{
    int helix_length = B - A + 1;
    for (int i = 0; i < helix_length; ++i)
    {
        pairs.push_back(Kinetics::pair(A + i, D - i));
    }
}
