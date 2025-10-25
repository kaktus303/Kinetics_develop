// loop.hpp
#pragma once
#include <vector>
#include <memory>
#include "heliset.hpp" // forward declaration + include
#include "constants.h"
using namespace GlobalConstants;
class Loop {
public:
    int input_helix;
    std::vector<int> output_helix;
    double energy = 0.0;
    std::shared_ptr<heliset> heliset1;

    Loop(int in, const std::vector<int>& out, std::shared_ptr<heliset> input_heliset);
    void energy_calculation();
    void hairpin_energy(int loop_length);
    void internal_energy(int loop_length);
    void sort();
};