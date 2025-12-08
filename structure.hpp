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
#include <iostream>
#include <fstream>
// ======================================================
// Компараторы (аналог Comparator_* из Java)
// ======================================================


// ======================================================
// Класс structure — основная модель формирования РНК
// ======================================================

class structure
{
public:
    // --- Константы ---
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
    std::shared_ptr<foldings> folding;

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
              const std::string &ID_val);

    // ======================================================
    // Основной цикл симуляции
    // ======================================================
    void run(bool logging, bool now_logging);

private:
    // ======================================================
    // Один шаг симуляции (монте-карло)
    // ======================================================
    double step(double current_time, foldings f);

    // ======================================================
    // Обновление графа структуры
    // ======================================================
    void update_graph3(double LiveTime, const std::vector<int> &exist_helises);
    int chooseNextState(const std::vector<double>& probabilities);
    double get_Livetime(double K);
};
struct PerehodResult
{
    double k;                               // константа для ExpRandom
    std::shared_ptr<foldings> next_perehod; // структура следующего перехода (или nullptr)
    int curr_pos;                           // текущая длина цепи
};
