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
    std::vector<int> helix_rs2;
    int RNA_length = 0;
    std::vector<double> k_break;
    int rib_start;
    int rib_end;
    int index = 0;
    // --- Объект складок ---
    std::shared_ptr<foldings> folding;
    std::ofstream ribo_trajectory;
    // --- Граф и динамика ---
    std::vector<std::vector<double>> graph_3;
    int ExistIndex = -1;
    int CurPos = 0;
    long long GlobalCount = 0;
    long long out_of_range_checks = 0;
    int count_new = 0;
    double time = 0.0;
    bool ribosome_inishilesd;
    // --- Управление логированием ---
    bool verbose = true;
    int cur_length = 0;
    std::vector<double> precomputed_codon_speeds;

    // Кэш результата get_not_now_pairs: список заблокированных пар
    // перевычисляется только при изменении (cur_length, rib_start, rib_end).
    // На шагах "переход между состояниями" эти трои не меняются -> кэш-хит.
    int nnp_cache_cl = -1;
    int nnp_cache_rs = -2;
    int nnp_cache_re = -2;
    std::vector<int> nnp_cache_result;
public:
    structure(std::shared_ptr<heliset> in_heliset,
              int length,
              const std::string &ID_val, std::shared_ptr<pairset> in_pairset);

    void run(bool logging, bool now_logging, bool end_flag);


    int chooseNextState(const std::vector<double> &probabilities);
    double get_Livetime(double K);
    void get_foldings_false();
    std::vector<int> get_not_now_helices(int cur_lenght);
    // Возвращает const-ссылку на кэшированный результат (без копирования).
    // Ссылка валидна до следующего вызова get_not_now_pairs на ЭТОМ ЖЕ объекте.
    const std::vector<int> &get_not_now_pairs(int cur_lenght, int start_rib, int end_rib);
    void run_with_pairs(bool logging, bool now_logging, bool end_flag);
    void write_ribosome_position(double current_time, int rib_start, int rib_end, double folding_energy);
    // bool check_ribosom_step(int rib_end, int cur_length, bool rib_init);
    double check_ribosom_step(int rib_end, int cur_length, bool rib_init);
    double make_next_state_perehod(double suma);
    double make_ribosome_move(double now_ribo_speed, double sum);
    double make_rna_grow(double suma);
    double check_grow_slow();
    int check_exist_pair(int i);
};
