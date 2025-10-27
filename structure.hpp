#pragma once
#include <vector>
#include <map>
#include <memory>
#include <string>
#include <algorithm>
#include <numeric>
#include <random>
#include <cstdio>
#include "helix.hpp"
#include "heliset.hpp"
#include "folding.hpp"

// ======================================================
// Компараторы (аналог Comparator_* из Java)
// ======================================================

// // Сравнение массивов bool (с конца)
// struct Comparator_exists {
//     bool operator()(const std::vector<bool>& a, const std::vector<bool>& b) const {
//         for (int i = static_cast<int>(a.size()) - 1; i >= 0; --i) {
//             if (a[i] == b[i]) continue;
//             return b[i]; // если b[i] true, то a < b
//         }
//         return false;
//     }
// };

// // Сравнение векторов по длине и значению
// struct Comparator_vector {
//     bool operator()(const std::vector<int>& a, const std::vector<int>& b) const {
//         if (a.size() < b.size()) return true;
//         if (a.size() > b.size()) return false;
//         for (size_t i = 0; i < a.size(); ++i) {
//             if (a[i] != b[i]) return a[i] < b[i];
//         }
//         return false;
//     }
// };

// // Сравнение по времени (по убыванию)
// struct Comparator_time {
//     bool operator()(float a, float b) const {
//         return a > b;
//     }
// };

// // Сравнение по энергии (по возрастанию)
// struct Comparator_energy {
//     bool operator()(float a, float b) const {
//         return a < b;
//     }
// };

// ======================================================
// Класс structure — основная модель формирования РНК
// ======================================================

class structure {
public:
    // --- Константы ---
    const double k_gr;   // скорость роста цепи
    const double Teta;   // общее время симуляции
    const int S = 500;   // размер TreeMap
    const int min_stack; // минимальный стек нуклеотидов

    // --- Идентификатор ---
    std::string ID;

    // --- Основные поля ---
    std::shared_ptr<heliset> heliset1;
    int heliset_size = 0;
    std::vector<bool> exists;
    std::vector<int> helix_rs2;
    int RNA_length = 0;
    std::vector<double> k_break;

    // --- Объект складок ---
    foldings folding;

    // --- Граф и динамика ---
    std::vector<std::vector<double>> graph_3;
    int ExistIndex = -1;
    int CurPos = 0;
    int GlobalCount = 0;
    int count_new = 0;
    double time = 0;

    // --- Управление логированием ---
    bool verbose = true;

public:
    // ======================================================
    // Конструктор
    // ======================================================
    structure(std::shared_ptr<heliset> in_heliset,
              int length,
              double k_gr_val,
              double Teta_val,
              int min_stack_val,
              const std::string& ID_val);

    // ======================================================
    // Основной цикл симуляции
    // ======================================================
void structure::run();

private:
    // ======================================================
    // Один шаг симуляции (монте-карло)
    // ======================================================
    double step(double current_time, foldings f);

    // ======================================================
    // Обновление графа структуры
    // ======================================================
    void update_graph3(double LiveTime, const std::vector<int>& exist_helises);
};
struct PerehodResult {
    double k;                                   // константа для ExpRandom
    std::shared_ptr<foldings> next_perehod;     // структура следующего перехода (или nullptr)
    int curr_pos;                               // текущая длина цепи
};

