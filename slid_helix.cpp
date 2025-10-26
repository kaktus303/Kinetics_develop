#pragma once
#include <string>
#include <vector>
#include <sstream>
#include <algorithm>
#include "slid_helix.hpp"
#include "helix.hpp"
using namespace GlobalConstants;
class slid_helix {
public:
    // параметры, относящиеся к спирали со скользящей петлей
    std::vector<int> slip_parts; // массив, который говорит какие спирали входят в неё

    // энергии куска от первой и второй спирали, их пересечения и скользящей петли
    double energy1 = 0.0;
    double energy2 = 0.0;
    double energy_cross = 0.0;

    int cross = 0; // длина пересечения
    std::vector<int> cross_pos; // номера пересечения
    std::vector<int> pos_h1; // номера альтернативных позиций из спирали 1
    std::vector<int> pos_h2; // номера альтернативных позиций из спирали 2

    int A1 = 0, B1 = 0, C1 = 0, D1 = 0;
    int A2 = 0, B2 = 0, C2 = 0, D2 = 0; // правые и левые плечи спиралей без пересечения

    bool left_slid = false;   // скользящая петля на левом плече
    bool bottom_slid = false; // спирали пересекаются неодноимёнными плечами

    // Конструктор: спираль со скользящей петлей получается из helix1 и helix2
    slid_helix(int h1, int h2, helix helix1,  helix helix2, bool bottom)
    {
        slip_parts.resize(2);
        slip_parts[0] = h1;
        slip_parts[1] = h2;

        int n1 = static_cast<int>(helix1.Left.size());  // длина существующей спирали
        int n2 = static_cast<int>(helix2.Left.size());  // длина спирали, которая хочет образоваться

        int A_1 = helix1.A; // начало левого плеча
        int A_2 = helix2.A;
        int B_1 = helix1.B; // конец левого плеча
        int B_2 = helix2.B;
        int C_1 = helix1.C; // начало правого плеча
        int C_2 = helix2.C;
        int D_1 = helix1.D; // конец правого плеча
        int D_2 = helix2.D;

        if (!bottom) { // пересекаются одноимённые плечи
            if (A_1 < A_2) { // helix1 лежит ниже
                cross = 0;
                if ((D_2 >= C_1) && (A_2 > B_1)) { // пересечение правых плечей, петля на левом, левые не пересекаются
                    left_slid = true;
                    cross = D_2 - C_1 + 1; // пересечение правых плечей
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = C_1 + i;
                        pos_h1[i] = B_1 - i;
                        pos_h2[i] = A_2 + cross - 1 - i;
                    }
                }
                if (D_2 < C_1 && A_2 <= B_1) { // пересечение левых плечей, петля на правом плече, правые не пересекаются
                    cross = B_1 - A_2 + 1; // пересечение левых плечей
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = A_2 + i;
                        pos_h1[i] = B_1 - i;
                        pos_h2[i] = A_2 + i; // (в Java было A_2 + i — оставляем аналогично)
                    }
                }
                if ((D_2 >= C_1) && (A_2 <= B_1)) { // оба типа пересечений возможны, выбираем максимум
                    int cross_l = 0;
                    if (A_2 <= B_1) cross_l = B_1 - A_2 + 1;
                    int cross_r = 0;
                    if (D_2 >= C_1) cross_r = D_2 - C_1 + 1;
                    if (cross_l >= cross_r) {
                        cross = cross_l;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = C_1 + i;
                            pos_h1[i] = B_1 - i;
                            pos_h2[i] = A_2 + cross - 1 - i;
                        }
                    } else { // если больше пересечение на правых плечах
                        cross = cross_r;
                        left_slid = true;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = A_2 + i;
                            pos_h1[i] = C_1 + cross - 1 - i;
                            pos_h2[i] = D_2 - i;
                        }
                    }
                }
                A1 = A_1;
                B1 = B_1 - cross;
                C1 = C_1 + cross;
                D1 = D_1;
                A2 = A_2 + cross;
                B2 = B_2;
                C2 = C_2;
                D2 = D_2 - cross;

                // энергия helix1, без пересечения
                energy1 = helix1.energy_calculation(helix1.Left.substr(cross),
                                                    helix1.Right.substr(cross));
                // энергия helix2, без пересечения
                energy2 = helix2.energy_calculation(helix2.Left.substr(cross),
                                                    helix2.Right.substr(cross));
                // энергия пересечения — как среднее между разницей энергий
                energy_cross = ((helix1.energy - energy1) + (helix2.energy - energy2)) / 2.0;
            }
            else { // A_1 >= A_2 : helix2 лежит ниже
                cross = 0;
                if ((D_1 >= C_2) && (A_1 > B_2)) {
                    left_slid = true;
                    cross = D_1 - C_2 + 1;
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = C_2 + i;
                        pos_h1[i] = A_1 + cross - 1 - i;
                        pos_h2[i] = B_2 - i;
                    }
                }
                if (D_1 < C_2 && A_1 <= B_2) {
                    cross = B_2 - A_1 + 1;
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = A_1 + i;
                        pos_h1[i] = A_1 + i;
                        pos_h2[i] = B_2 - i;
                    }
                }
                if ((D_1 >= C_2) && (A_1 <= B_2)) {
                    int cross_l = 0;
                    if (A_1 <= B_2) cross_l = B_2 - A_1 + 1;
                    int cross_r = 0;
                    if (D_1 >= C_2) cross_r = D_1 - C_2 + 1;
                    if (cross_l >= cross_r) {
                        cross = cross_l;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = A_1 + i;
                            pos_h1[i] = C_2 + cross - 1 - i;
                            pos_h2[i] = D_1 - i;
                        }
                    } else {
                        cross = cross_r;
                        left_slid = true;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = C_2 + i;
                            pos_h1[i] = helix2.B - i;
                            pos_h2[i] = A_1 + cross - 1 - i;
                        }
                    }
                }
                A1 = A_1 + cross;
                B1 = B_1;
                C1 = C_1;
                D1 = D_1 - cross;
                A2 = A_2;
                B2 = B_2 - cross;
                C2 = C_2 + cross;
                D2 = D_2;

                energy1 = helix1.energy_calculation(helix1.Left.substr(cross),
                                                    helix1.Right.substr(cross));
                energy2 = helix2.energy_calculation(helix2.Left.substr(cross),
                                                    helix2.Right.substr(cross));
                energy_cross = ((helix1.energy - energy1) + (helix2.energy - energy2)) / 2.0;
            }
        } else { // bottom == true : пересекаются разноимённые плечи
            bottom_slid = true;
            if (A_1 < A_2) { // helix1 лежит ниже
                cross = 0;
                if ((D_2 >= C_1) && (A_2 > B_1)) {
                    // пересечение правых плечей
                    cross = std::min(D_2 - C_1 + 1, B_1 - A_2 + 1);
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = C_1 + i;
                        pos_h1[i] = B_1 - i;
                        pos_h2[i] = A_2 + cross - 1 - i;
                    }
                }
                if (D_2 < C_1 && A_2 <= B_1) {
                    cross = std::min(B_1 - A_2 + 1, D_2 - C_1 + 1);
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = A_2 + i;
                        pos_h1[i] = B_1 - i;
                        pos_h2[i] = A_2 + i;
                    }
                }
                if ((D_2 >= C_1) && (A_2 <= B_1)) {
                    int cross_l = B_1 - A_2 + 1;
                    int cross_r = D_2 - C_1 + 1;
                    if (cross_l >= cross_r) {
                        cross = cross_l;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = C_1 + i;
                            pos_h1[i] = B_1 - i;
                            pos_h2[i] = A_2 + cross - 1 - i;
                        }
                    } else {
                        cross = cross_r;
                        left_slid = true;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = A_2 + i;
                            pos_h1[i] = C_1 + cross - 1 - i;
                            pos_h2[i] = D_2 - i;
                        }
                    }
                }
                A1 = A_1;
                B1 = B_1 - cross;
                C1 = C_1 + cross;
                D1 = D_1;
                A2 = A_2 + cross;
                B2 = B_2;
                C2 = C_2;
                D2 = D_2 - cross;

                energy1 = helix1.energy_calculation(helix1.Left.substr(cross),
                                                    helix1.Right.substr(cross));
                energy2 = helix2.energy_calculation(helix2.Left.substr(cross),
                                                    helix2.Right.substr(cross));
                energy_cross = ((helix1.energy - energy1) + (helix2.energy - energy2)) / 2.0;
            } else { // A_1 >= A_2
                cross = 0;
                if ((D_1 >= C_2) && (A_1 > B_2)) {
                    cross = std::min(D_1 - C_2 + 1, B_2 - A_1 + 1);
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = C_2 + i;
                        pos_h1[i] = A_1 + cross - 1 - i;
                        pos_h2[i] = D_2 - i;
                    }
                }
                if (D_1 < C_2 && A_1 <= B_2) {
                    cross = std::min(B_2 - A_1 + 1, D_1 - C_2 + 1);
                    cross_pos.assign(cross, 0);
                    pos_h1.assign(cross, 0);
                    pos_h2.assign(cross, 0);
                    for (int i = 0; i < cross; ++i) {
                        cross_pos[i] = A_1 + i;
                        pos_h1[i] = A_1 + i;
                        pos_h2[i] = B_2 - i;
                    }
                }
                if ((D_1 >= C_2) && (A_1 <= B_2)) {
                    int cross_l = B_2 - A_1 + 1;
                    int cross_r = D_1 - C_2 + 1;
                    if (cross_l >= cross_r) {
                        cross = cross_l;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = A_1 + i;
                            pos_h1[i] = C_2 + cross - 1 - i;
                            pos_h2[i] = D_1 - i;
                        }
                    } else {
                        cross = cross_r;
                        left_slid = true;
                        cross_pos.assign(cross, 0);
                        pos_h1.assign(cross, 0);
                        pos_h2.assign(cross, 0);
                        for (int i = 0; i < cross; ++i) {
                            cross_pos[i] = C_2 + i;
                            pos_h1[i] = helix2.B - i;
                            pos_h2[i] = A_1 + cross - 1 - i;
                        }
                    }
                }

                A1 = A_1 + cross;
                B1 = B_1;
                C1 = C_1;
                D1 = D_1 - cross;
                A2 = A_2;
                B2 = B_2 - cross;
                C2 = C_2 + cross;
                D2 = D_2;

                energy1 = helix1.energy_calculation(helix1.Left.substr(cross),
                                                    helix1.Right.substr(cross));
                energy2 = helix2.energy_calculation(helix2.Left.substr(cross),
                                                    helix2.Right.substr(cross));
                energy_cross = ((helix1.energy - energy1) + (helix2.energy - energy2)) / 2.0;
            }
        }
    }

    // записываем позиции пересечения (аналог Java toString)
    std::string toString() const {
        std::ostringstream sb;
        for (int i = 0; i < cross; ++i) {
            if (i > 0) sb << ", ";
            sb << cross_pos[i] << "=" << pos_h1[i] << ":" << pos_h2[i];
        }
        return sb.str();
    }
};

