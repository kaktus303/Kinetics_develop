#pragma once
#include <vector>
#include <memory>
#include <string>
#include "pair.hpp"
#include "heliset.hpp"
#include "perehod.hpp"
#include "constants.h"

using namespace GlobalConstants;
class perehod;
class pair;
class heliset;
class pairset;
class loop
{
public:
    int input_helix;               // индекс входящей спирали
    std::vector<int> output_helix; // выходящие спирали
    double energy;
    std::shared_ptr<heliset> heliset1;
    std::shared_ptr<heliset> pairset1;
    enum LoopType
    {
        HAIRPIN,
        INTERNAL,
        MULTI,
        EXTERNAL
    };

    LoopType type;
    int lenght_of_loop = -1;
    int closing_pair_idx;                 // Индекс в pairset закрывающей (внешней) пары
    std::vector<int> inner_pairs_indices; // Индексы в pairset внутренних пар (ветвей)
    std::vector<int> unpaired_nodes;      // Список индексов нуклеотидов, которые не спарены

    // Конструктор, который сразу анализирует содержимое петли
    loop(int c_idx,
         const std::vector<int> &n2p,
         const std::shared_ptr<pairset> &ps,
         LoopType t = HAIRPIN);

    // Метод для расчета энергии (пример)
    loop(int in, const std::vector<int> &out, std::shared_ptr<heliset> input_heliset);

    void energy_calculation();
    void hairpin_energy(int loop_length);
    // Модель AskDesign: выпячивание/внутренняя петля зависят от обеих сторон
    // (l_loop — неспаренных нт слева, r_loop — справа), а не только от суммы.
    void internal_energy(int l_loop, int r_loop);
    void sort();
};

class foldings
{
public:
    std::vector<perehod> perehody;
    std::vector<perehod> now_perehody;
    std::vector<double> outside_const;
    bool checked = false;
    void *owner_group = nullptr;
    double livetime = 0.0;
    std::vector<int8_t> down_loop;
    std::vector<int8_t> up_loop;
    std::shared_ptr<heliset> heliset1;
    std::shared_ptr<pairset> pairset1;
    int heliset_size = 0;
    double total_rate = 0.0;
    std::vector<std::shared_ptr<loop>> folding; // структура РНК
    double folding_energy = 0.0;
    double loops_energy = 0.0;
    std::vector<bool> exists;
    std::vector<bool> exists_pairs;
    std::vector<double> time_graph;
    std::vector<double> now_consts;
    std::vector<Kinetics::pair> pairs;
    double metric = 0.0;
    int number_of_pairs = 0;
    // std::vector<bool> exists;

    // Конструкторы
    foldings(std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset);
    foldings(std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset, std::shared_ptr<pairset> in_pairset);
    foldings(const foldings &f);
    foldings() = default;
    // Методы
    void energy_calculation();
    void loops_add();
    void delete_helix(int t);
    void add_helix(int t);
    double if_add_helix(int t);
    std::string bracket_dots(int sequence_length);
    std::vector<int> index_exists_true();
    std::vector<int> upper_helix(int k);
    void generate_perehods();
    void print_folding(foldings f, std::string seq);
    void add_to_graph(double CurrTime, double LiveTime);
    void normalize_graph();
    void make_now_perehods(std::vector<int> not_now_helices);
    bool can_be_now(std::vector<int> not_now_helices);
    void get_pairs();
    std::vector<bool> reconstruct_helices_from_bool(std::shared_ptr<pairset> ps);
    std::vector<loop> detect_all_loops(std::shared_ptr<pairset> ps);
    void generate_perehods_with_pairs();
    void make_now_perehods_with_pairs(const std::vector<int> &not_now_pairs);
    bool can_be_now_pairs(std::vector<int> not_now_pairs,std::vector<bool> buff_exists);
};
