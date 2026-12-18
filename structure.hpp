// Состояние одной траектории, продвижение времени и выбор событий.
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
    std::shared_ptr<heliset> heliset1;
    std::shared_ptr<pairset> pairset1;
    int rib_start;
    int rib_end;
    int index = 0;
    std::shared_ptr<foldings> folding;
    long long GlobalCount = 0;
    long long out_of_range_checks = 0;
    double time = 0.0;
    bool ribosome_inishilesd;
    int cur_length = 0;
    std::vector<double> precomputed_codon_speeds;

    // Ключ кэша запрещённых пар задают длина цепи и обе границы рибосомы.
    int nnp_cache_cl = -1;
    int nnp_cache_rs = -2;
    int nnp_cache_re = -2;
    std::vector<int> nnp_cache_result;
    structure(std::shared_ptr<heliset> in_heliset, std::shared_ptr<pairset> in_pairset);

    int chooseNextState(const std::vector<double> &probabilities);
    double get_Livetime(double K);
    const std::vector<int> &get_not_now_pairs(int cur_lenght, int start_rib, int end_rib);
    void run_with_pairs(bool end_flag);
    double check_ribosom_step(int rib_end, int cur_length, bool rib_init);
    double make_next_state_perehod(double suma);
    double make_ribosome_move(double sum);
    double make_rna_grow(double suma);
    double check_grow_slow();
    int check_exist_pair(int i);
};
