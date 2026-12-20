// Параметры Turner 2004 при 37 °C для одной цепи без висячих концов (RNAeval -d0).
// Внутренние расчёты целочисленные. В месте передачи результата симулятору
// одна единица таблицы (0,01 ккал/моль) преобразуется в 10 кал/моль.
#pragma once
#include "tables.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string_view>

namespace Turner2004
{
inline constexpr int calories = 10;

/// Нумерация после удаления неопределённых оснований из таблиц ViennaRNA.
inline int base(char c)
{
    switch (c)
    {
    case 'a': return 0;
    case 'c': return 1;
    case 'g': return 2;
    case 'u': return 3;
    default: throw std::invalid_argument("Turner 2004: неизвестный нуклеотид");
    }
}

/// Пары ориентированы по направлению обхода петли.
inline int pair_type(char left, char right)
{
    // Строки и столбцы A C G U, значения CG GC GU UG AU UA.
    constexpr int types[4][4] = {
        {-1, -1, -1,  4}, {-1, -1,  0, -1},
        {-1,  1, -1,  2}, { 5, -1,  3, -1},
    };
    const int type = types[base(left)][base(right)];
    if (type < 0)
        throw std::invalid_argument("Turner 2004: недопустимая пара");
    return type;
}

/// Штраф за концевую AU или GU, включая обратные ориентации.
inline int terminal(int type)
{
    return type >= 2 ? data::terminal_au : 0;
}

/// После 30 нт используем логарифмическую экстраполяцию ViennaRNA при 37 °C.
inline int initiation(const int (&table)[31], int length)
{
    if (length <= 30)
        return table[length];
    return table[30] + static_cast<int>(107.856 * std::log(length / 30.0));
}

/// Правое плечо уже развёрнуто. Вторая пара читается со стороны внутренней петли.
inline int stem(std::string_view left, std::string_view right)
{
    int sum = 0;
    for (std::size_t i = 1; i < left.size(); ++i)
        sum += data::stack[pair_type(left[i - 1], right[i - 1])][pair_type(right[i], left[i])];
    return sum;
}

/// Для особых петель таблица включает замыкающую пару и задаёт полный вклад.
inline int hairpin(std::string_view seq, int i, int j)
{
    const int length = j - i - 1;
    const int type = pair_type(seq[i], seq[j]);
    if (length == 3 || length == 4 || length == 6)
    {
        const auto motif = seq.substr(i, length + 2);
        for (const auto &entry : data::special)
            if (motif == entry.sequence)
                return entry.energy;
    }
    const int start = initiation(data::hairpin, length);
    if (length == 3)
        return start + terminal(type);
    return start + data::mismatch_hairpin[type][base(seq[i + 1])][base(seq[j - 1])];
}

/// Между парами (i,j) и (p,q) лежат два участка длиной left и right.
/// Внутренняя пара (q,p) и её соседние нуклеотиды читаются в обратном направлении.
inline int interior(std::string_view seq, int i, int j, int p, int q)
{
    const int left = p - i - 1, right = j - q - 1;
    const int small = std::min(left, right), large = std::max(left, right);
    const int outer = pair_type(seq[i], seq[j]), inner = pair_type(seq[q], seq[p]);
    if (small == 0)
    {
        if (large == 0)
            return data::stack[outer][inner];
        // Стекинг сохраняется только через однонуклеотидное выпячивание.
        const int ends = large == 1 ? data::stack[outer][inner] : terminal(outer) + terminal(inner);
        return initiation(data::bulge, large) + ends;
    }

    const int a = base(seq[i + 1]), b = base(seq[j - 1]);
    const int c = base(seq[p - 1]), d = base(seq[q + 1]);
    if (left == 1 && right == 1)
        return data::int11[outer][inner][a][b];
    if (left == 1 && right == 2)
        return data::int21[outer][inner][a][d][b];
    if (left == 2 && right == 1)
        return data::int21[inner][outer][d][a][c];
    if (left == 2 && right == 2)
        return data::int22[outer][inner][a][c][d][b];

    const auto &mismatch = small == 1 ? data::mismatch_internal_1n
                           : small == 2 && large == 3 ? data::mismatch_internal_23
                                                       : data::mismatch_internal;
    const int asymmetry = std::min(data::max_asymmetry, (large - small) * data::asymmetry);
    return initiation(data::internal, left + right) + asymmetry
           + mismatch[outer][a][b] + mismatch[inner][d][c];
}

/// Линейная модель мультипетли. В число ветвей входит замыкающая спираль.
inline int multibranch(int branches, int unpaired)
{
    return data::ml_closing + branches * data::ml_branch + unpaired * data::ml_unpaired;
}
} // namespace Turner2004
