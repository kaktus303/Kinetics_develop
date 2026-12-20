// Петли, вторичная структура и время пребывания в каждом состоянии.
#pragma once
#include <vector>
#include <memory>
#include <optional>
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

    int lenght_of_loop = -1;
    void sort();
    loop(int in, const std::vector<int> &out, std::shared_ptr<heliset> input_heliset);

    void energy_calculation();
    void hairpin_energy(int loop_length);
    // Модель AskDesign: выпячивание/внутренняя петля зависят от обеих сторон
    // (l_loop — неспаренных нт слева, r_loop — справа), а не только от суммы.
    void internal_energy(int l_loop, int r_loop);
};

class foldings
{
    // Даже пустой набор ограничений может быть результатом фильтрации.
    std::optional<std::vector<int>> last_blocked_pairs;

  public:
    // Маска пар задаётся самим состоянием. Конфигурация фиксирована на время запуска.
    struct RibosomeRate
    {
        int start, end, chain_length;
        double rate;
        long long out_of_range_checks;
    };
    std::optional<RibosomeRate> ribosome_rate;
    std::vector<perehod> perehody;
    // Индексы в perehody в порядке выбора. При смене ограничений сохраняются адресаты переходов.
    std::vector<std::size_t> active_transitions;
    double livetime = 0.0;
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

    // Конструкторы
    foldings(std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset);
    foldings(std::vector<bool> exists1, std::shared_ptr<heliset> in_heliset, std::shared_ptr<pairset> in_pairset);
    foldings(const foldings &f);
    foldings() = default;
    // Методы
    void energy_calculation();
    void loops_add();
    std::string bracket_dots(int sequence_length);
    std::vector<int> index_exists_true();
    std::vector<int> upper_helix(int k);
    void add_to_graph(double CurrTime, double LiveTime);
    void normalize_graph();
    std::vector<bool> reconstruct_helices_from_bool(std::shared_ptr<pairset> ps);
    void generate_perehods_with_pairs();
    void make_now_perehods_with_pairs(const std::vector<int> &not_now_pairs);
};
