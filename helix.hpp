// Координаты и последовательности двух плеч спирали.
#pragma once
#include <string>
#include <vector>
#include <cmath>
#include <sstream>
#include <iostream>
#include "constants.h"
#include "pair.hpp"

using namespace GlobalConstants;

class helix
{
  public:
    // === Координаты ===
    int A; ///< начало левого плеча
    int B; ///< конец левого плеча
    int C; ///< начало правого плеча
    int D; ///< конец правого плеча

    // === Последовательности ===
    std::string Left;  ///< левая цепь
    std::string Right; ///< правая цепь (реверсированная)
    // === Энергетические параметры ===
    double energy = 0.0; ///< энергия спирали, кал/моль
    std::vector<Kinetics::pair> pairs;

    helix(int A_par, int B_par, int C_par, int D_par, const std::string &seq);

    double energy_calculation(std::string Left, std::string Right); // подсчет энергии

    int length() const;

    bool operator<(const helix &other) const;
    double mismatchpartin();
    double mismatchpartout();
    void get_pairs();
};
