// helix.hpp / helix.cpp
// Перевод с Java: helix.java
// Автор оригинала: Luda (2003)
// Перевод: ChatGPT, 2025
//
// Назначение: описывает структуру спирали РНК (левая и правая цепи, энергия, скорость разрушения и т.д.)

#include <string>
#include <vector>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <algorithm>
#include "helix.hpp"

// Здесь предполагается наличие глобальных параметров rna1 (см. Java: rna1.k0 и др.)
namespace rna1 {
    // TODO: замените на реальные значения из вашего Java-проекта
    constexpr double k0 = 1.0; // скорость образования пары
}

// ===============================
// Класс helix (перевод с Java)
// ===============================
class helix {
public:
    // --- Поля (атрибуты) ---
    int A, B;               // начало и конец левого плеча
    int C, D;               // начало и конец правого плеча
    std::string Left;       // левая цепь
    std::string Right;      // правая цепь (реверс)
    double energy = 0.0;    // энергия шпильки (кал/моль)
    double k_break = 0.0;   // константа скорости разрушения
    std::vector<double> graph; // график (например, зависимости энергии)
    double grown_time = 0.0;   // момент времени роста спирали

    // --- Физические константы ---
    const double k0 = rna1::k0;  // скорость образования пары
    const double R = 1.987;      // газовая постоянная (кал/моль·K)
    const double T = 310.0;      // температура в Кельвинах
    const double RT = R * T;     // произведение R*T

    // ===============================
    // Конструкторы
    // ===============================

    // Конструктор без скользящей петли
    helix(int A_par, int B_par, int C_par, int D_par, const std::string& seq)
        : A(A_par), B(B_par), C(C_par), D(D_par)
    {
        // Подстроки в Java: seq.substring(A, B+1)
        Left = seq.substr(A, B - A + 1);
        // Правая цепь (обратная)
        std::string temp = seq.substr(C, D - C + 1);
        Right.assign(temp.rbegin(), temp.rend());
        energy = energy_calculation(Right, Left);
        k_break_calculation();
    }

    // Конструктор со скользящей петлёй
    helix(int A_par, int B_par, int C_par, int D_par,
          const std::string& seq, const std::string& slid_loop)
        : A(A_par), B(B_par), C(C_par), D(D_par)
    {
        Left = seq.substr(A, B - A + 1);
        std::string temp = seq.substr(C, D - C + 1);
        Right.assign(temp.rbegin(), temp.rend());
        energy_calculation_slid(slid_loop);
        k_break_calculation();
    }

    // ===============================
    // Методы
    // ===============================

    // Расчёт энергии спирали без скользящей петли
    double energy_calculation(std::string Left,std::string Right) {
        // Простейшая модель (пример, нужно заменить формулой из оригинала Java)
        // В оригинале: использовались эмпирические таблицы пар оснований.
        energy = -2.0 * (B - A + 1); // пример: каждая пара = -2 кал/моль
        return 0.0;
    }

    // Расчёт энергии спирали со скользящей петлёй
    void energy_calculation_slid(const std::string& slid_loop) {
        // Упрощённо: базовая энергия + штраф за длину петли
        int loop_len = (int)slid_loop.size();
        energy = -2.0 * (B - A + 1) + 0.5 * loop_len;
    }

    // Расчёт константы разрушения (по формуле Аррениуса)
    void k_break_calculation() {
        // В оригинале Java: k_break = k0 * exp(-energy / RT)
        k_break = k0 * std::exp(-energy / RT);
    }

    // Проверка пересечения двух спиралей (как в Java: intersect)
    bool intersect(const helix& h) const {
        // Пересекаются, если диапазоны по левому плечу перекрываются
        return (A <= h.B && B >= h.A) || (C <= h.D && D >= h.C);
    }

    // Длина спирали
    int length() const {
        return std::min(B - A + 1, D - C + 1);
    }

    // Сравнение по координатам (для сортировки)
    bool operator<(const helix& other) const {
        if (A != other.A) return A < other.A;
        return D < other.D;
    }

    // Вывод информации о спирали
    std::string to_string() const {
        std::ostringstream ss;
        ss << "Helix(A=" << A << ", B=" << B
           << ", C=" << C << ", D=" << D
           << ", energy=" << energy
           << ", k_break=" << k_break << ")";
        return ss.str();
    }
};
