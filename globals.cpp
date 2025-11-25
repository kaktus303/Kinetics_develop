// globals.cpp
#pragma once
#include "globals.hpp"
// Здесь создаём сам объект
std::map<std::vector<int>, std::shared_ptr<loop>> loops_list;
std::vector<std::shared_ptr<foldings>> foldings_list;
std::string main_sequence;
