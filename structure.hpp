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
#include "pair.hpp"
#include "heliset.hpp"
#include "folding.hpp"
#include <iostream>
#include <fstream>
class structure
{
public:
    // --- Константы ---
    // --- Идентификатор ---
    std::string ID;

    // --- Основные поля ---
    std::shared_ptr<heliset> heliset1;
    std::shared_ptr<pairset> pairset1;
    int heliset_size = 0;
    std::vector<bool> exists;
    //td::vector<bool> now_exists;
    std::vector<int> helix_rs2;
    int RNA_length = 0;
    std::vector<double> k_break;

    // --- Объект складок ---
    std::shared_ptr<foldings> folding;
    std::ofstream ribo_trajectory;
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
    structure(std::shared_ptr<heliset> in_heliset,
              int length,
              const std::string &ID_val, std::shared_ptr<pairset> in_pairset);

    void run(bool logging, bool now_logging, bool end_flag);


    int chooseNextState(const std::vector<double> &probabilities);
    double get_Livetime(double K);
    void get_foldings_false();
    std::vector<int> get_not_now_helices(int cur_lenght);
    std::vector<int> get_not_now_pairs(int cur_lenght, int start_rib, int end_rib);
    void run_with_pairs(bool logging, bool now_logging, bool end_flag);
    void write_ribosome_position(double current_time, int rib_start, int rib_end, double folding_energy);
};
