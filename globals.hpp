// global_data.hpp
#pragma once
#include <vector>
#include <vector>
#include <memory>
#include <string>
#include <map>
#include "folding.hpp"
extern std::map<std::vector<int>, std::shared_ptr<loop>> loops_list; // объявление (не создаёт переменную)
extern std::vector<std::shared_ptr<foldings>> foldings_list;
extern std::string main_sequence;