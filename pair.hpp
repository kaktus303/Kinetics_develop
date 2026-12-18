// Нуклеотидная пара с координатами в исходной цепи.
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

namespace Kinetics
{
class pair
{
  public:
    int B;
    int A;

    pair(int A1, int B1);

    bool check_pair(int cur_lenght);
};
}
