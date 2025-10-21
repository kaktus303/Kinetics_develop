#pragma once
/**
 * @file SlidHelix.hpp
 * @brief Класс SlidHelix — модель двух спиралей со "скользящей петлёй" (перевод с Java)
 *
 * Данный класс описывает взаимодействие двух спиралей РНК (helix1 и helix2),
 * которые могут пересекаться своими плечами, образуя скользящую петлю.
 * Реализует расчёт областей пересечения и энергии.
 */

#include <vector>
#include <string>
#include <sstream>
#include <iostream>
#include "helix.hpp" // зависимость от класса helix

/**
 * @class SlidHelix
 * @brief Представляет систему из двух спиралей со скользящей петлёй.
 */
class slid_helix {
public:
    // --- Индексы спиралей, входящих в систему ---
    std::vector<int> slip_parts; ///< номера спиралей, участвующих в петле

    // --- Энергетические параметры ---
    double energy1 = 0.0;       ///< энергия первой спирали без пересечения
    double energy2 = 0.0;       ///< энергия второй спирали без пересечения
    double energy_cross = 0.0;  ///< энергия пересечения
    int cross = 0;              ///< длина пересечения

    // --- Позиции ---
    std::vector<int> cross_pos; ///< номера позиций пересечения
    std::vector<int> pos_h1;    ///< позиции в первой спирали
    std::vector<int> pos_h2;    ///< позиции во второй спирали

    // --- Координаты спиралей без пересечения ---
    int A1 = 0, B1 = 0, C1 = 0, D1 = 0;
    int A2 = 0, B2 = 0, C2 = 0, D2 = 0;

    // --- Флаги состояния ---
    bool left_slid = false;     ///< скользящая петля на левом плече
    bool bottom_slid = false;   ///< пересекаются разноимённые плечи

public:
    /**
     * @brief Конструктор для системы спиралей со скользящей петлёй
     * @param h1 индекс первой спирали
     * @param h2 индекс второй спирали
     * @param helix1 первая спираль
     * @param helix2 вторая спираль
     * @param bottom если true — пересекаются разноимённые плечи
     */
    slid_helix(int h1, int h2, const helix& helix1, const helix& helix2, bool bottom) {
        slip_parts = { h1, h2 };

        int n1 = helix1.Left.length();
        int n2 = helix2.Left.length();

        int A_1 = helix1.A, B_1 = helix1.B, C_1 = helix1.C, D_1 = helix1.D;
        int A_2 = helix2.A, B_2 = helix2.B, C_2 = helix2.C, D_2 = helix2.D;

        // --- Случай 1: пересекаются одноимённые плечи ---
        if (!bottom) {
            if (A_1 < A_2) {
                handleUpperOverlap(helix1, helix2, n1, n2,
                                   A_1, B_1, C_1, D_1, A_2, B_2, C_2, D_2, false);
            } else {
                handleUpperOverlap(helix2, helix1, n2, n1,
                                   A_2, B_2, C_2, D_2, A_1, B_1, C_1, D_1, true);
            }
        }
        // --- Случай 2: пересекаются разноимённые плечи ---
        else {
            bottom_slid = true;
            if (C_2 < A_1) {
                handleBottomOverlap(helix1, helix2, n1, n2,
                                    A_1, B_1, C_1, D_1, A_2, B_2, C_2, D_2, true);
            } else {
                handleBottomOverlap(helix1, helix2, n1, n2,
                                    A_1, B_1, C_1, D_1, A_2, B_2, C_2, D_2, false);
            }
        }
    }

    /// @brief Текстовое представление пересечений
    std::string to_string() const {
        std::ostringstream sb;
        for (int i = 0; i < cross; ++i) {
            sb << cross_pos[i] << "=" << pos_h1[i] << ":" << pos_h2[i] << ", ";
        }
        return sb.str();
    }

private:
    // ------------------------------
    // Вспомогательные методы
    // ------------------------------

    void handleUpperOverlap(const helix& h1, const helix& h2,
                            int n1, int n2,
                            int A_1, int B_1, int C_1, int D_1,
                            int A_2, int B_2, int C_2, int D_2,
                            bool reversed) {
        cross = 0;

        // Пересечение правых плеч — петля на левом
        if ((D_2 >= C_1) && (A_2 > B_1)) {
            left_slid = true;
            cross = D_2 - C_1 + 1;
            fillPositions(C_1, B_1, A_2, cross, true);
        }

        // Пересечение левых плеч — петля на правом
        if (D_2 < C_1 && A_2 <= B_1) {
            cross = B_1 - A_2 + 1;
            fillPositions(A_2, C_1, D_2, cross, false);
        }

        // Пересечение обоих плеч
        if (A_2 <= B_1 && D_2 >= C_1) {
            int cross_l = B_1 - A_2 + 1;
            int cross_r = D_2 - C_1 + 1;
            if (cross_l > cross_r)
                fillPositions(C_1, B_1, A_2, cross_l, false);
            else {
                left_slid = true;
                fillPositions(A_2, C_1, D_2, cross_r, true);
            }
        }

        // --- Энергетические расчёты ---
        A1 = A_1;
        B1 = B_1 - cross;
        C1 = C_1 + cross;
        D1 = D_1;
        A2 = A_2 + cross;
        B2 = B_2;
        C2 = C_2;
        D2 = D_2 - cross;

        energy1 = estimateEnergy(h1.Left.substr(0, n1 - cross),
                                 h1.Right.substr(0, n1 - cross));
        energy2 = estimateEnergy(h2.Left.substr(cross),
                                 h2.Right.substr(cross));
        energy_cross = ((h1.energy - energy1) + (h2.energy - energy2)) / 2.0;
    }

    void handleBottomOverlap(const helix& h1, const helix& h2,
                             int n1, int n2,
                             int A_1, int B_1, int C_1, int D_1,
                             int A_2, int B_2, int C_2, int D_2,
                             bool left) {
        cross = left ? D_2 - A_1 + 1 : D_1 - A_2 + 1;
        cross_pos.resize(cross);
        pos_h1.resize(cross);
        pos_h2.resize(cross);

        for (int i = 0; i < cross; ++i) {
            cross_pos[i] = left ? (A_1 + i) : (A_2 + i);
            pos_h1[i] = left ? (D_1 - i) : (A_1 + cross - 1 - i);
            pos_h2[i] = left ? (A_2 + cross - 1 - i) : (D_2 - i);
        }

        A1 = A_1 + cross;
        B1 = B_1;
        C1 = C_1;
        D1 = D_1 - cross;
        A2 = A_2 + cross;
        B2 = B_2;
        C2 = C_2;
        D2 = D_2 - cross;

        energy1 = estimateEnergy(h1.Left.substr(cross), h1.Right.substr(cross));
        energy2 = estimateEnergy(h2.Left.substr(cross), h2.Right.substr(cross));
        energy_cross = ((h1.energy - energy1) + (h2.energy - energy2)) / 2.0;
    }

    void fillPositions(int cross_start, int h1_end, int h2_start, int len, bool leftSide) {
        cross = len;
        cross_pos.resize(len);
        pos_h1.resize(len);
        pos_h2.resize(len);

        for (int i = 0; i < len; ++i) {
            if (leftSide) {
                cross_pos[i] = cross_start + i;
                pos_h1[i] = h1_end - i;
                pos_h2[i] = h2_start + len - 1 - i;
            } else {
                cross_pos[i] = cross_start + i;
                pos_h1[i] = h1_end + len - 1 - i;
                pos_h2[i] = h2_start - i;
            }
        }
    }

    // Заглушка для вызова Java-метода energy_calculation(subseq1, subseq2)
    double estimateEnergy(const std::string& left, const std::string& right) const {
        // В Java это отдельный метод helix.energy_calculation(String, String)
        // Здесь можно подключить соответствующую физическую модель.
        return -2.0 * std::min(left.size(), right.size());
    }
};
