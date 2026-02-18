#pragma once
#include <vector>
#include <map>
#include <memory>
#include <string>
#include <algorithm>
#include <numeric>
#include <random>
#include <cstdio>
#include <iostream>
#include <fstream>
//#include "globals.hpp"
namespace Kinetics {
class pair
{
public:
    int B;
    int A;
    char first;
    char second;
    double energy;

    pair(int A1, int B1);
    // void energy_calculation();
    bool check_pair(int cur_lenght);
};
}
