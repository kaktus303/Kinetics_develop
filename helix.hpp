#pragma once
/**
 * @file helix.hpp
 * @brief Класс helix — модель спирали РНК (перевод с Java версии Luda, 2003)
 * @author ...
 * @date 2025
 *
 * Данный класс описывает одну спираль: её координаты на левой и правой цепи,
 * последовательности нуклеотидов, энергию образования и константу разрушения.
 *
 * Используются физические константы:
 *  - R = 1.987 кал/(моль·K)
 *  - T = 310 K (примерно 37°C)
 *
 * Энергия и скорость разрушения рассчитываются по упрощённым формулам,
 * приведённым в оригинальном Java-коде.
 */

#include <string>
#include <vector>
#include <cmath>
#include <sstream>
#include <iostream>
#include "constants.h"
using namespace GlobalConstants;

// Глобальные физико-химические параметры (эквивалент rna1.* из Java)
namespace rna1 {
    /// Константа скорости образования пары оснований (с^-1)
    inline constexpr double k0 = 1.0;  // TODO: заменить на реальное значение из проекта
}

/**
 * @class helix
 * @brief Представляет одну спираль (шпильку) РНК
 *
 * Поля соответствуют координатам на левой и правой цепях молекулы,
 * а также энергетическим характеристикам данной спирали.
 */
class helix {
public:
    // === Координаты ===
    int A;  ///< начало левого плеча
    int B;  ///< конец левого плеча
    int C;  ///< начало правого плеча
    int D;  ///< конец правого плеча

    // === Последовательности ===
    std::string Left;   ///< левая цепь
    std::string Right;  ///< правая цепь (реверсированная)

    // === Энергетические параметры ===
    double energy = 0.0;      ///< энергия шпильки, кал/моль
    double k_break = 0.0;     ///< константа разрушения, c⁻¹
    std::vector<double> graph; ///< графическая информация (энергия vs длина, опционально)
    double grown_time = 0.0;   ///< момент времени роста спирали

    // === Физические константы ===
    static constexpr double R  = 1.987; ///< газовая постоянная (кал/(моль·K))
    static constexpr double T  = 310.0; ///< температура, K (примерно 37°C)
    static constexpr double RT = R * T; ///< произведение R*T
    static constexpr double k0 = rna1::k0; ///< базовая скорость образования пары

    // === Конструкторы ===

    /**
     * @brief Создать спираль без скользящей петли
     * @param A_par начало левого плеча
     * @param B_par конец левого плеча
     * @param C_par начало правого плеча
     * @param D_par конец правого плеча
     * @param seq полная последовательность нуклеотидов
     */
    helix(int A_par, int B_par, int C_par, int D_par, const std::string& seq);

    /**
     * @brief Создать спираль со скользящей петлёй
     * @param A_par начало левого плеча
     * @param B_par конец левого плеча
     * @param C_par начало правого плеча
     * @param D_par конец правого плеча
     * @param seq полная последовательность нуклеотидов
     * @param slid_loop последовательность петли
     */
    helix(int A_par, int B_par, int C_par, int D_par,
          const std::string& seq, const std::string& slid_loop);

    // === Методы ===

    /// @brief Рассчитать энергию без петли
   double energy_calculation(std::string Left,std::string Right);

    /// @brief Рассчитать энергию с учётом скользящей петли
    /// @param slid_loop последовательность петли
    void energy_calculation_slid(const std::string& slid_loop);

    /// @brief Рассчитать константу разрушения по формуле Аррениуса
    void k_break_calculation();

    /// @brief Проверить пересечение диапазонов двух спиралей
    /// @param h другая спираль
    /// @return true, если диапазоны перекрываются
    bool intersect(const helix& h) const;

    /// @brief Получить длину спирали (число пар оснований)
    int length() const;

    /// @brief Сравнение по координатам для сортировки
    bool operator<(const helix& other) const;

    /// @brief Вывод информации о спирали в текстовом виде
    std::string to_string() const;
};

