
#include <string>
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include "helix.hpp"
#include "globals.hpp"

using namespace GlobalConstants;

// Конструктор без скользящей петли
helix::helix(int A_par, int B_par, int C_par, int D_par, const std::string &seq)
    : A(A_par), B(B_par), C(C_par), D(D_par), time_graph(graph_step, 0.0)
{
    // Подстроки в Java: seq.substring(A, B+1)
    Left = seq.substr(A, B - A + 1);
    // Правая цепь (обратная)
    std::string temp = seq.substr(C, D - C + 1);
    Right.assign(temp.rbegin(), temp.rend());
    // Порядок аргументов зависит от модели энергии.
    // Новая модель (AskDesign): (Left, Right) — стекинг считается вдоль 5'->3'
    // верхней нити, как в HelCalc/StaComp (rnaunit.c). Таблица стекинга
    // зеркально-несимметрична (gc/cg=-3.4 ккал, cg/gc=-2.0 ккал).
    // Старая модель: (Right, Left) — прежний порядок вызова, который давал
    // энергию "зеркальной" спирали; оставлен для бит-в-бит совместимости
    // со старыми результатами.
    if (energy_model == 0)
        energy = energy_calculation(Right, Left);
    else
        energy = energy_calculation(Left, Right);
    // k_break_calculation();
}

// void helix::energy_calculation_slid(const std::string &slid_loop)
// {
//     // Упрощённо: базовая энергия + штраф за длину петли
//     int loop_len = (int)slid_loop.size();
//     energy = -2.0 * (B - A + 1) + 0.5 * loop_len;
// }

// Длина спирали
int helix::length() const
{
    return std::min(B - A + 1, D - C + 1);
}

// Сравнение по координатам (для сортировки)
bool helix::operator<(const helix &other) const
{
    if (A != other.A)
        return A < other.A;
    return D < other.D;
}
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

double helix::mismatchpartout()
{
    return -MismatchGain[seqcode(main_sequence[A])][seqcode(main_sequence[C])][seqcode(main_sequence[A - 1])][seqcode(main_sequence[C - 1])];
}
double helix::mismatchpartin()
{
    // std::cout << "'''" << MismatchGain[main_sequence[B]][main_sequence[D]][main_sequence[B + 1]][main_sequence[D - 1]] << "'''";
    return -MismatchGain[seqcode(main_sequence[B])][seqcode(main_sequence[D])][seqcode(main_sequence[B + 1])][seqcode(main_sequence[D + 1])];
}
void helix::add_to_graph(double CurrTime, double LiveTime)
{
    double time_start = CurrTime;
    double time_end = std::min(CurrTime + LiveTime, Teta);

    int n_start = static_cast<int>((graph_step * time_start) / Teta);
    int n_end = static_cast<int>((graph_step * time_end) / Teta);

    if (n_start >= graph_step)
        return;

    for (int i = n_start; i <= n_end && i < graph_step; ++i)
    {
        double next_time = ((i + 1) < graph_step)
                               ? ((i + 1) * Teta) / graph_step
                               : Teta;

        double delta = std::min(next_time, time_end) - time_start;
        if (delta <= 0)
            break;

        time_graph[i] += delta;
        time_start = next_time;
    }
}
void helix::normalize_graph()
{
    double dt = Teta / graph_step;
    for (double &v : time_graph)
    {
        v /= (M * dt);
    }
}
bool helix::check_helix(int curr_pos)
{
    if (this->B < curr_pos && this->D < curr_pos && this->A < curr_pos && this->C < curr_pos)
    {
        //std::cout << "True";
        return true;
    }
    else
    {
        //std::cout << "False";
        return false;
    }
}
void helix::get_pairs()
{
    int helix_length = B - A + 1;
    for(int i = 0; i < helix_length; ++i)
    {
        pairs.push_back(Kinetics::pair(A + i, D - i));
    }
}