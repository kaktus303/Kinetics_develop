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
    std::vector<double> time_graph;
    // === Энергетические параметры ===
    double energy = 0.0;       ///< энергия шпильки, кал/моль
    double k_break = 0.0;      ///< константа разрушения, c⁻¹
    std::vector<Kinetics::pair> pairs;
    std::vector<double> graph; ///< графическая информация (энергия vs длина, опционально)
 
    helix(int A_par, int B_par, int C_par, int D_par, const std::string &seq);

    double energy_calculation(std::string Left, std::string Right); // подсчет энергии

    void energy_calculation_slid(const std::string &slid_loop);

    void k_break_calculation();
    int length() const;

    bool operator<(const helix &other) const;
    double mismatchpartin(); // функкции для рассчета энергии
    double mismatchpartout(); 
    void add_to_graph(double CurrTime, double LiveTime); // создание графика времени
    void normalize_graph(); // вспомогательная функция для графика времени
    bool check_helix(int curr_pos);
    void get_pairs();
    std::string to_string() const;
};
