// foldings.hpp
#pragma once
#include <vector>
#include <memory>
#include "loop.hpp"
#include "heliset.hpp"

class Foldings {
public:
    static constexpr double R = 1.987;
    static constexpr double T = 310.0;
    static constexpr double RT = R * T;

    std::vector<std::shared_ptr<Foldings>> transitions;
    std::vector<double> outside_const;
    bool checked = false;
    std::vector<std::shared_ptr<Loop>> folding;
    double folding_energy = 0.0;
    double loops_energy = 0.0;
    std::vector<bool> exists;
    std::shared_ptr<heliset> heliset1;
    int heliset_size;

    Foldings(const std::vector<bool>& exists1, std::shared_ptr<heliset> in_heliset);
    Foldings(const Foldings& other); // copy constructor
    void energy_calculation();
    void loops_add();
    std::vector<int> upper_helix(int k);
    void add_helix(int t);
    void delete_helix(int t);
    double if_add_helix(int t);
    std::string bracket_dots(int seq_len) const;
    std::vector<int> index_exists_true() const;
    bool clover_check() const;
};