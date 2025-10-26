#pragma once
#include <vector>
#include <memory>
#include <string>
#include "heliset.hpp"
#include <map>
#include "folding.hpp"
class rna1 {
    std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
};