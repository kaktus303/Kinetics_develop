#pragma once
#include <string>
#include <vector>
#include <sstream>
#include <algorithm>
#include "helix.hpp"
#include "constants.h"
using namespace GlobalConstants;
//----------------------------------------------------
// Класс slid_helix — спираль со скользящей петлей.
//----------------------------------------------------
class slid_helix {
public:
    // Какие спирали участвуют (индексы в массиве всех helices)
    std::vector<int> slip_parts;

    // Энергетические параметры
    double energy1 = 0.0;
    double energy2 = 0.0;
    double energy_cross = 0.0;

    // Пересечение спиралей
    int cross = 0;
    std::vector<int> cross_pos; // позиции пересечения
    std::vector<int> pos_h1;    // позиции от первой спирали
    std::vector<int> pos_h2;    // позиции от второй спирали

    // Координаты участков спиралей
    int A1 = 0, B1 = 0, C1 = 0, D1 = 0;
    int A2 = 0, B2 = 0, C2 = 0, D2 = 0;

    // Флаги
    bool left_slid = false;   // скользящая петля на левом плече
    bool bottom_slid = false; // пересечение разноимённых плеч

    //------------------------------------------------
    // Конструктор
    //------------------------------------------------
    slid_helix(int h1, int h2,
               const helix &helix1,
               const helix &helix2,
               bool bottom);

    //------------------------------------------------
    // Возврат строкового представления пересечения
    //------------------------------------------------
    std::string toString() const;
};

//====================================================
// Реализация методов (включена прямо в .hpp для inline)